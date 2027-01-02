#!/usr/local/bin/Rscript --vanilla

library("optparse")
suppressMessages(library("dplyr"))
suppressMessages(library("tidyverse"))
suppressMessages(library("ggplot2"))
library("grid")

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, help="Folder with the files to create the graph", metavar="Input folder"),
  make_option(c("-a", "--auc"), type="character", default=NULL, help="Path for AUC graph", metavar="Path for AUC graph"),
  make_option(c("-f", "--fdr"), type="character", default=NULL, help="Path for FDR graph", metavar="Path for FDR graph"),
  make_option(c("-p", "--power"), type="character", default=NULL, help="Path for Power graph", metavar="Path for Power graph"),
  make_option(c("-s", "--score"), type="character", default=NULL, help="Path for Score graph", metavar="Path for Scores graph"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Name of the output tsv file", metavar="Output tsv File name"),
  make_option(c("-t", "--tests"), type="character", default=NULL, help="Comma-separated method codes to read (DA_tests, or paired_DA_tests); goes with --effect_sizes. Without both, every result folder is read", metavar="Method codes"),
  make_option(c("-e", "--effect_sizes"), type="character", default=NULL, help="Comma-separated effect sizes to read, spelled as in the folder names (DA_effectSize); goes with --tests", metavar="Effect sizes"),
  make_option(c("-c", "--comparisons"), type="character", default=NULL, help="The comparisons to read, <levelA>!<levelB>, separated by / (which no file name can have). Without it, every comparison is read", metavar="Comparisons")
);

here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source(file.path(if (length(here)) dirname(normalizePath(here)) else "workflow/scripts", "da_custom_methods.R"))   # da_left_out_lines()

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$input)){
  print_help(opt_parser)
  stop("At least one argument must be supplied (input file)", call.=FALSE)
}

print(opt$input)

# Each input file is DAtest's testDA()$table for one method, effect size and comparison:
#   <input>/effectSize–<N>–<code>/<levelA>!<levelB>.tsv
# The effect size and the method code are read only from the name of the file's own folder, and a
# file belongs to a test only when its code is identical to the test's code. (Matching codes anywhere
# in the path made "lin" take every file whose path contains "baseline", "adx" take the "adxs" files,
# and so on.)
# N is a DA_effectSize value as Snakemake writes it, i.e. as Python prints the YAML number: 2, 1.5,
# 2.0 (for a YAML 2.0), 1e-05 (for 0.00001). DAtest takes any non-negative effect size, and
# DA_effectsize.R / DApair_effectsize.R run it with as.numeric() of this same text, as done below.
layout_pattern = "^effectSize–([0-9]+(?:\\.[0-9]+)?(?:[eE][-+]?[0-9]+)?)–(.+)$"

if (!dir.exists(opt$input)) stop("Input folder not found: ", opt$input, call. = FALSE)
effectDirs = list.dirs(path = opt$input, recursive = FALSE)
dirNames = basename(effectDirs)

# With --tests and --effect_sizes (the rules pass DA_tests, or paired_DA_tests, and DA_effectSize), only the folders of
# the configured codes and effect sizes are read, in folder order as without them. Folders left from an earlier config
# would otherwise add their methods and effect sizes to the table and the plots: they are named on one WARNING line.
# A configured folder that is missing, or holds no .tsv file, stops the run.
if (!is.null(opt$tests) || !is.null(opt$effect_sizes)) {
  if (is.null(opt$tests) || is.null(opt$effect_sizes)) {
    stop("--tests and --effect_sizes go together: give both, or neither to read every result folder", call. = FALSE)
  }
  splitValues = function(x) { v = trimws(strsplit(x, ",", fixed = TRUE)[[1]]); unique(v[nzchar(v)]) }
  configCodes = splitValues(opt$tests)
  configSizes = splitValues(opt$effect_sizes)
  if (length(configCodes) == 0 || length(configSizes) == 0) {
    stop("No method codes (--tests) or no effect sizes (--effect_sizes) given for ", opt$input,
         ": DA_tests (paired_DA_tests for paired_diff) and DA_effectSize must each list at least one value", call. = FALSE)
  }
  configured = unique(paste0("effectSize–", rep(configSizes, each = length(configCodes)), "–", configCodes))
  extraDirs = dirNames[!dirNames %in% configured]
  if (length(extraDirs) > 0) {
    message("WARNING: ignoring folder(s) in ", opt$input, " that are not among the configured method codes and effect sizes: ",
            paste(extraDirs, collapse = ", "))
  }
  hasTsv = vapply(configured, function(d) {
    f = list.files(file.path(opt$input, d), full.names = TRUE)
    any(endsWith(f, ".tsv") & !dir.exists(f))
  }, logical(1))
  if (any(!hasTsv)) {
    stop("Result folder(s) missing in ", opt$input, ", or holding no .tsv file, for the configured method codes and effect sizes: ",
         paste(configured[!hasTsv], collapse = ", "),
         ". The codes come from DA_tests (paired_DA_tests for paired_diff) and the effect sizes from DA_effectSize.", call. = FALSE)
  }
  keep = dirNames %in% configured
  effectDirs = effectDirs[keep]
  dirNames = dirNames[keep]
}
dirParts = regmatches(dirNames, regexec(layout_pattern, dirNames, perl = TRUE))
isEffectDir = lengths(dirParts) == 3
# A folder named like a result folder whose name does not parse would silently lose its rows from the
# table, the plots and the Dunn test, so it stops the run. Other folders are only reported.
badDirs = dirNames[!isEffectDir & startsWith(dirNames, "effectSize–")]
if (length(badDirs) > 0) {
  stop("Folder(s) in ", opt$input, " not named effectSize–<N>–<code> with a number N such as 2 or 1.5: ",
       paste(badDirs, collapse = ", "), call. = FALSE)
}
if (any(!isEffectDir)) {
  message("WARNING: ignoring folder(s) in ", opt$input, " not named effectSize–<N>–<code>: ",
          paste(dirNames[!isEffectDir], collapse = ", "))
}

# One row per result folder: the effect size and method code from its name
effectFolders = tibble(dir = effectDirs[isEffectDir],
                       effect_size = as.numeric(vapply(dirParts[isEffectDir], `[`, character(1), 2)),
                       test_type = vapply(dirParts[isEffectDir], `[`, character(1), 3))
# Two names for one effect size and code (effectSize–2–lin and effectSize–2.0–lin, e.g. one left from
# an earlier spelling of DA_effectSize) would give rows that can't be told apart
sameKey = duplicated(effectFolders[c("effect_size", "test_type")]) |
  duplicated(effectFolders[c("effect_size", "test_type")], fromLast = TRUE)
if (any(sameKey)) {
  stop("Folders in ", opt$input, " give the same effect size and method code, so their rows can't be told apart: ",
       paste(basename(effectFolders$dir[sameKey]), collapse = ", "),
       ". Keep only one of them, and only one spelling of that value in DA_effectSize.", call. = FALSE)
}

# One row per result file: its path, and the effect size and method code of its folder
resultFiles = bind_rows(lapply(seq_len(nrow(effectFolders)), function(i) {
  files = list.files(effectFolders$dir[i], full.names = TRUE)
  files = files[endsWith(files, ".tsv") & !dir.exists(files)]
  tibble(file = files, effect_size = effectFolders$effect_size[i], test_type = effectFolders$test_type[i])
}))
# With --comparisons (the rules pass the comparisons of this run), files of other comparisons are left from an earlier
# mapping file or subject column: they are not read, and are named on one WARNING line.
if (!is.null(opt$comparisons) && nrow(resultFiles) > 0) {
  current = sub("\\.tsv$", "", basename(resultFiles$file)) %in% strsplit(opt$comparisons, "/", fixed = TRUE)[[1]]
  if (any(!current)) {
    message("WARNING: ignoring comparison(s) in ", opt$input, " that are not part of this run (left from an earlier one): ",
            paste(unique(sub("\\.tsv$", "", basename(resultFiles$file[!current]))), collapse = ", "))
  }
  resultFiles = resultFiles[current, ]
}
if (nrow(resultFiles) == 0) {
  stop("No DAtest result files in ", opt$input,
       ": expected <input>/effectSize–<N>–<code>/<levelA>!<levelB>.tsv", call. = FALSE)
}
myFiles = resultFiles$file

# Extract comparisons (e.g., "Subgingival_plaque!Supragingival_plaque")
comparisons = basename(myFiles) %>%
  gsub(pattern = "\\.tsv$", replacement = "", .) %>%
  unique()

# Types of test (e.g., "abc2", "wil"), in folder order
typesOfTests = unique(resultFiles$test_type)

# Extract comparisons from file names
get_comparison <- function(path) {
  tools::file_path_sans_ext(basename(path))
}

# Function to read all tables for a specific test (only the files whose code is exactly theTest)
theTestTables = function(theTest){
  files = resultFiles[resultFiles$test_type == theTest, ]
  bind_rows(lapply(seq_len(nrow(files)), function(i) {
    read_tsv(files$file[i], show_col_types = FALSE) %>%
      mutate(
        comparison = get_comparison(files$file[i]),
        effect_size = files$effect_size[i],
        test_type = theTest
      )
  }))
}

# Build the final table
theTestFiles = lapply(typesOfTests, theTestTables) %>%
  bind_rows() %>%
  mutate(score = (AUC - 0.5) * Power - FDR)

# A method that could not be scored has one row without numbers and the reason in the column left_out (da_scored() in
# da_custom_methods.R). The comparison is ranked without it, also when only one effect size has no score: the means of the methods are
# compared over the same effect sizes. left_out then gives the reason in each of its rows, and the log and the plots name the method.
ranked = theTestFiles
panels = comparisons                         # the comparisons with a method that is ranked
everywhere = unique(theTestFiles$Method)     # the methods that are ranked in all of them: they get the mean over the comparisons
leftOutNote = NULL
if ("left_out" %in% names(theTestFiles)) {
  theTestFiles = theTestFiles[c(setdiff(names(theTestFiles), "left_out"), "left_out")]
  why = theTestFiles$left_out
  one = paste(theTestFiles$test_type, theTestFiles$comparison, sep = "\n")   # one method in one comparison
  for (k in unique(one[!is.na(why)])) {
    rows = which(one == k & !is.na(why))
    rows = rows[order(theTestFiles$effect_size[rows])]
    sizes = split(theTestFiles$effect_size[rows], factor(why[rows], unique(why[rows])))
    theTestFiles$left_out[one == k] = if (length(sizes) == 1 && length(rows) == sum(one == k)) names(sizes) else
      paste0("at effect size", ifelse(lengths(sizes) > 1, "s ", " "), vapply(sizes, paste, "", collapse = ", "), ": ", names(sizes), collapse = "; ")
  }
  leftOutNote = da_left_out_lines(theTestFiles)
  message(paste(c("", paste("NOTE:", leftOutNote[1]), leftOutNote[-1]), collapse = "\n"))
  ranked = theTestFiles[is.na(theTestFiles$left_out), names(theTestFiles) != "left_out"]
  if (nrow(ranked) == 0) stop(if (all(is.na(theTestFiles$score))) "No method could be scored" else "No method has a score at every effect size",
                              ", so there is nothing to rank. The lines above give the reasons.", call. = FALSE)
  panels = unique(ranked$comparison)
  partly = ranked$test_type %in% theTestFiles$test_type[!is.na(theTestFiles$left_out) & theTestFiles$comparison %in% panels]
  everywhere = unique(ranked$Method[!partly])
  leftOutNote = c("", strwrap(leftOutNote, width = 115, exdent = 4),
                  if (any(partly)) "Only the methods that are ranked in every panel have a black triangle.")
}


###### Functions ######
plotAUC = function(){

# Ensure effect size is factor for legend/transparency
theTestFiles <- ranked %>%
  mutate(effect_size_factor = as.factor(effect_size))

# Create numeric Method for x-axis manipulation
method_levels <- unique(theTestFiles$Method)
method_map <- data.frame(Method = method_levels, Method_numeric = 1:length(method_levels))

# Join numeric mapping back into main data
theTestFiles <- theTestFiles %>%
  left_join(method_map, by = "Method")

# Global means per method, to be nudged right
global_meansAUC <- theTestFiles %>%
  filter(Method %in% everywhere) %>%
  group_by(Method, Method_numeric) %>%
  summarise(GlobalMean = mean(AUC, na.rm = TRUE), .groups = "drop") %>%
  mutate(Method_nudged = Method_numeric + 0.4)

# Effect-size-specific means per method & comparison, to be nudged + jittered
effect_meansAUC <- theTestFiles %>%
  group_by(comparison, Method, Method_numeric, effect_size_factor) %>%
  summarise(EffectMean = mean(AUC, na.rm = TRUE), .groups = "drop") %>%
  mutate(Method_nudged = Method_numeric + 0.4)

# Plot
AUC <- ggplot(theTestFiles, aes(x = Method_numeric, y = AUC)) +
  
  # Raw AUC points
  geom_jitter(aes(alpha = effect_size_factor), color = "black", width = 0.2, height = 0, size = 1) +
  
  # Effect size means: white circles, nudged + jittered horizontally
  geom_point(data = effect_meansAUC,
             aes(x = Method_nudged, y = EffectMean, alpha = effect_size_factor),
             inherit.aes = FALSE,
             shape = 21, fill = "blue", color = "black", size = 5,
             position = position_jitter(width = 0.1, height = 0)) +
  
  # Global means: black triangle, nudged right (no jitter)
  geom_point(data = global_meansAUC,
             aes(x = Method_nudged, y = GlobalMean),
             inherit.aes = FALSE,
             shape = 24, fill = "black", color = "white", size = 7) +
  
  # Reference line at AUC = 0.5
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
  
  # Facet per comparison
  facet_wrap(~ comparison, ncol = 1, scales = "free_y") +
  
  # Use numeric scale for x, with original method labels
  scale_x_continuous(
    breaks = method_map$Method_numeric,
    labels = method_map$Method
  ) +
  
  # Labels & styling
  labs(
    x = "Method",
    y = "AUC",
    alpha = "Effect Size",
    caption = paste(c(
      "• Black dots: individual AUCs (transparency = effect size)",
      "• Blue circles: per-effect-size means (transparency = effect size)",
      "• Black triangles: global mean across comparisons (nudged)",
      "• Dashed red line = AUC = 0.5 = random performance, means spiked features are randomly spread with non-spiked.",
      "Therefore, we want an AUC as high as possible. That is, spiked features should have low p-values (ie they have been identified)",
      leftOutNote), collapse = "\n"
    )
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    strip.text = element_text(face = "bold", size = 11),
    plot.caption = element_text(size = 9),
    legend.position = "right"
  )
return(AUC)
}
plotPower = function(){
  #### POWER ####
  # Ensure effect size is factor for alpha/transparency
  theTestFiles <- ranked %>%
    mutate(effect_size_factor = as.factor(effect_size))
  
  # Create numeric mapping for Method
  method_levels <- unique(theTestFiles$Method)
  method_map <- data.frame(Method = method_levels, Method_numeric = 1:length(method_levels))
  
  # Join numeric x-position to data
  theTestFiles <- theTestFiles %>%
    left_join(method_map, by = "Method")
  
  # Global mean Power per method
  global_meansPower <- theTestFiles %>%
    filter(Method %in% everywhere) %>%
    group_by(Method, Method_numeric) %>%
    summarise(GlobalMean = mean(Power, na.rm = TRUE), .groups = "drop") %>%
    mutate(Method_nudged = Method_numeric + 0.4)
  
  # Effect-size-specific mean Power
  effect_meansPower <- theTestFiles %>%
    group_by(comparison, Method, Method_numeric, effect_size_factor) %>%
    summarise(EffectMean = mean(Power, na.rm = TRUE), .groups = "drop") %>%
    mutate(Method_nudged = Method_numeric + 0.4)
  
  # Plot
  Power <- ggplot(theTestFiles, aes(x = Method_numeric, y = Power)) +
    
    # Raw Power points
    geom_jitter(aes(alpha = effect_size_factor), color = "black", width = 0.2, height = 0, size = 1) +
    
    # Effect size means: green circles, jittered horizontally
    geom_point(data = effect_meansPower,
               aes(x = Method_nudged, y = EffectMean, alpha = effect_size_factor),
               inherit.aes = FALSE,
               shape = 21, fill = "darkgreen", color = "black", size = 5,
               position = position_jitter(width = 0.1, height = 0)) +
    
    # Global means: black triangle, nudged only
    geom_point(data = global_meansPower,
               aes(x = Method_nudged, y = GlobalMean),
               inherit.aes = FALSE,
               shape = 24, fill = "black", color = "white", size = 7) +
    
    # Facet by comparison
    facet_wrap(~ comparison, ncol = 1, scales = "free_y") +
    
    # Numeric x-axis with original method names
    scale_x_continuous(
      breaks = method_map$Method_numeric,
      labels = method_map$Method
    ) +
    
    # Labels & caption
    labs(
      x = "Method",
      y = "Power",
      alpha = "Effect Size",
      caption = paste(c(
        "• Black dots: individual Power values (transparency = effect size)",
        "• Green circles: per-effect-size means (jittered + nudged)",
        "• Black triangles: global mean across all comparisons (nudged)",
        "• Power is the proportion of spiked features that are significant after multiple p-value corrections.",
        "The higher the power, the better.",
        leftOutNote), collapse = "\n"
      )
    ) +
    
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      strip.text = element_text(face = "bold", size = 11),
      plot.caption = element_text(size = 9),
      legend.position = "right"
    )
  
  return(Power)
}
plotFDR = function(){
  #### FDR ####
  # Ensure effect size is a factor for alpha/transparency
  theTestFiles <- ranked %>%
    mutate(effect_size_factor = as.factor(effect_size))
  
  # Numeric x-axis for method
  method_levels <- unique(theTestFiles$Method)
  method_map <- data.frame(Method = method_levels, Method_numeric = 1:length(method_levels))
  
  theTestFiles <- theTestFiles %>%
    left_join(method_map, by = "Method")
  
  # Global FDR means per method
  global_meansFDR <- theTestFiles %>%
    filter(Method %in% everywhere) %>%
    group_by(Method, Method_numeric) %>%
    summarise(GlobalMean = mean(FDR, na.rm = TRUE), .groups = "drop") %>%
    mutate(Method_nudged = Method_numeric + 0.4)
  
  # Effect-size-specific FDR means
  effect_meansFDR <- theTestFiles %>%
    group_by(comparison, Method, Method_numeric, effect_size_factor) %>%
    summarise(EffectMean = mean(FDR, na.rm = TRUE), .groups = "drop") %>%
    mutate(Method_nudged = Method_numeric + 0.4)
  
  # Plot
  FDR <- ggplot(theTestFiles, aes(x = Method_numeric, y = FDR)) +
    
    # Jittered individual FDR points
    geom_jitter(aes(alpha = effect_size_factor), color = "black", width = 0.2, height = 0, size = 1) +
    
    # Effect size means: white circles, jittered horizontally
    geom_point(data = effect_meansFDR,
               aes(x = Method_nudged, y = EffectMean, alpha = effect_size_factor),
               inherit.aes = FALSE,
               shape = 21, fill = "maroon", color = "black", size = 5,
               position = position_jitter(width = 0.1, height = 0)) +
    
    # Global means: black triangle, nudged right
    geom_point(data = global_meansFDR,
               aes(x = Method_nudged, y = GlobalMean),
               inherit.aes = FALSE,
               shape = 24, fill = "black", color = "white", size = 7) +
    
    # Facet per comparison
    facet_wrap(~ comparison, ncol = 1, scales = "free_y") +
    
    # Method names on x-axis
    scale_x_continuous(
      breaks = method_map$Method_numeric,
      labels = method_map$Method
    ) +
    
    # Labels and caption
    labs(
      x = "Method",
      y = "False Discovery Rate (FDR)",
      alpha = "Effect Size",
      caption = paste(c(
        "• Black dots: individual FDR values (transparency = effect size)",
        "• Maroon circles: per-effect-size means (jittered + nudged)",
        "• Black triangles: global mean across comparisons (nudged)",
        "• FDR is the proportion of significant features that were NOT spiked (after multiple comparison adjustment) and therefore shouldn't be significant",
        "• Lower is better — high FDR indicates false positives",
        leftOutNote), collapse = "\n"
      )
    ) +
    
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      strip.text = element_text(face = "bold", size = 11),
      plot.caption = element_text(size = 9),
      legend.position = "right"
    )
  
  return(FDR)
}
plotScore = function(){
  #### SCORE ####
  # Ensure effect size is a factor for alpha/transparency
  theTestFiles <- ranked %>%
    mutate(effect_size_factor = as.factor(effect_size))
  
  # Numeric mapping for Method axis
  method_levels <- unique(theTestFiles$Method)
  method_map <- data.frame(Method = method_levels, Method_numeric = 1:length(method_levels))
  
  theTestFiles <- theTestFiles %>%
    left_join(method_map, by = "Method")
  
  # Global mean scores per method
  global_meansScore <- theTestFiles %>%
    filter(Method %in% everywhere) %>%
    group_by(Method, Method_numeric) %>%
    summarise(GlobalMean = mean(score, na.rm = TRUE), .groups = "drop") %>%
    mutate(Method_nudged = Method_numeric + 0.4)
  
  # Per-effect-size mean scores
  effect_meansScore <- theTestFiles %>%
    group_by(comparison, Method, Method_numeric, effect_size_factor) %>%
    summarise(EffectMean = mean(score, na.rm = TRUE), .groups = "drop") %>%
    mutate(Method_nudged = Method_numeric + 0.4)
  
  # Plot
  Score <- ggplot(theTestFiles, aes(x = Method_numeric, y = score)) +
    
    # Raw score points
    geom_jitter(aes(alpha = effect_size_factor), color = "black", width = 0.2, height = 0, size = 1) +
    
    # Effect size means (blue circles, jittered horizontally)
    geom_point(data = effect_meansScore,
               aes(x = Method_nudged, y = EffectMean, alpha = effect_size_factor),
               inherit.aes = FALSE,
               shape = 21, fill = "orange", color = "black", size = 5,
               position = position_jitter(width = 0.1, height = 0)) +
    
    # Global mean scores (black triangles, nudged right)
    geom_point(data = global_meansScore,
               aes(x = Method_nudged, y = GlobalMean),
               inherit.aes = FALSE,
               shape = 24, fill = "black", color = "white", size = 7) +
    
    # Facet by comparison
    facet_wrap(~ comparison, ncol = 1, scales = "free_y") +
    
    # Original Method labels on x-axis
    scale_x_continuous(
      breaks = method_map$Method_numeric,
      labels = method_map$Method
    ) +
    
    # Labels & styling
    labs(
      x = "Method",
      y = "Score",
      title = "Score",
      alpha = "Effect Size",
      caption = paste(c(
        "• Black dots: individual scores (transparency = effect size)",
        "• Orange circles: per-effect-size mean scores (jittered + nudged)",
        "• Black triangles: global mean score across comparisons (nudged)",
        "• Score = (AUC - 0.5) * Power - FDR",
        "• The higher the Score, the better the method is estimated to be",
        leftOutNote), collapse = "\n"
      )
    ) +
    
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1),
      strip.text = element_text(face = "bold", size = 11),
      plot.caption = element_text(size = 9),
      legend.position = "right"
    )
  
  return(Score)
}
########################

set.seed(1234)   # the points are spread sideways at random (jitter): the same results give the same plots
AUC = plotAUC()
Power = plotPower()
FDR = plotFDR()
Score = plotScore()

rm(plotAUC,plotPower,plotFDR,plotScore)
gc()

write_tsv(theTestFiles,opt$output)

svgHeight = 10*length(panels) + 0.15*length(leftOutNote)   # each line below the plots on the methods that are left out adds to it
svg(opt$auc, width = 10, height = svgHeight)
AUC
dev.off()

svg(opt$power,width = 10, height = svgHeight)
Power
dev.off()

svg(opt$fdr,width = 10, height = svgHeight)
FDR
dev.off()

svg(opt$score ,width = 10, height = svgHeight)
Score
dev.off()