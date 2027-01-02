#!/usr/local/bin/Rscript --vanilla

# paired_diff, design check. Run by the checkpoint makeBiomForEffectSizePaired after pairwise_biom.R has written the
# comparisons ({A}!{B}.tsv and .txt) of one group, before any DA job. It
#   - writes the paired design of each comparison, the methods that its ranking leaves out and the codes with which paired_diff
#     does not start (with why), to --output, and prints it;
#   - removes from --dir the comparisons it does not analyse ("Not analysed"): those with fewer than 2 subjects with
#     samples in both groups, and those with samples that have no group value (pairwise_biom.R makes "A!" of them);
#   - stops when --tests has no code, when the subject column is unusable (not given, not in the mapping file, or with no
#     value for any sample), or no comparison of the group is left.
# It does not stop for a method that cannot run on a comparison: the ranking goes on without it, and the others run.

suppressWarnings(suppressMessages(library("optparse")))
here = sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
scripts_dir = if (length(here)) dirname(normalizePath(here)) else "workflow/scripts"
source(file.path(scripts_dir, "da_custom_methods.R"))
source(file.path(scripts_dir, "da_paired.R"))

option_list = list(
  make_option(c("-d", "--dir"), type="character", default=NULL, help="Folder with the comparisons of one group, from pairwise_biom.R"),
  make_option(c("-c", "--category"), type="character", default=NULL, help="Group column (config key group)"),
  make_option(c("-u", "--subjectID"), type="character", default="", help="Subject column (config key subjectID)"),
  make_option(c("-t", "--tests"), type="character", default="", help="paired_DA_tests, separated by commas"),
  make_option(c("-o", "--output"), type="character", default=NULL, help="Design record to write (paired_design.txt)")
)
opt = parse_args(OptionParser(option_list = option_list))
codes = strsplit(trimws(opt$tests), "[[:space:],]+")[[1]]
codes = codes[nzchar(codes)]
if (!length(codes)) stop("Config key paired_DA_tests lists no method for paired_diff. List at least one code, for example wil (data/falaphyl.yaml has them all).", call. = FALSE)

maps = .sort_bytes(list.files(opt$dir, pattern = "\\.txt$", full.names = TRUE))
if (!length(maps)) stop("pairwise_biom.R wrote no comparisons to ", opt$dir, call. = FALSE)
no_group = lapply(maps, paired_no_group, group_col = opt$category)
blank = lengths(no_group) > 0
designs = vector("list", length(maps))
designs[!blank] = lapply(maps[!blank], function(f) paired_read_design(sub("\\.txt$", ".tsv", f), f, opt$category, opt$subjectID))
analysable = !blank & vapply(designs, function(d) !is.null(d) && d$n_paired >= 2, logical(1))

refused = codes[vapply(codes, function(code) code %in% c(names(.removed_codes), names(.paired_refused)) ||
                                              !code %in% paired_codes(), logical(1))]
lines = c(paste0("paired_diff design for ", opt$category, " (subject column ", opt$subjectID, ")"),
          paste0("Methods (paired_DA_tests): ", paste(codes, collapse = ", ")))
no_start = setdiff(refused, setdiff(names(.paired_refused), .paired_no_start))
for (code in refused) lines = c(lines, paste0(if (code %in% no_start) "Remove from paired_DA_tests: " else "Left out of the ranking in every comparison: ",
                                              code, ", because ", paired_problems(code, NULL)[1], "."))
lines = c(lines, "")
ranked = FALSE
for (d in designs[analysable]) {
  lines = c(lines, format(d))
  for (code in setdiff(codes, refused)) {
    problems = paired_problems(code, d)
    if (length(problems)) lines = c(lines, paste0("  Left out of the ranking: ", code, ", because ", paste(problems, collapse = "; "), ".")) else ranked = TRUE
    for (note in paired_notes(code, d)) lines = c(lines, paste0("  WARNING for ", code, ": ", note, "."))
  }
  lines = c(lines, "")
}
skipped = sub("\\.txt$", "", basename(maps[!analysable]))
for (i in which(!analysable)) {
  d = designs[[i]]
  # Samples left out for no subject or no reads may be why: name them, and then do not call the groups between-subject.
  left_out = if (blank[i]) NULL else paired_left_out_samples(d)
  lines = c(lines, if (blank[i]) paste0("Not analysed: ", sub("\\.txt$", "", basename(maps[i])), ". ",
                                        length(no_group[[i]]), " of its samples have no value in ", opt$category, " (",
                                        .show_ids(no_group[[i]]), "), so it is not a comparison of two groups.") else
    paste0("Not analysed: ", d$comparison, ". ", d$n_paired, " of its ", d$n_subjects, " subjects have samples in both ",
           d$levels[1], " and ", d$levels[2], ", so there is no within-subject difference to test",
           if (length(left_out)) "." else " (diff compares these groups between subjects)."), left_out)
}
if (length(skipped)) lines = c(lines, "")
if (!any(analysable)) {
  message(paste(lines, collapse = "\n"))
  non_blank = designs[!blank]
  # The subject column is unusable when no sample of the group has a value there. This is checked for the whole group,
  # not in paired_design(): a comparison of two levels whose samples have no subject (controls, say) is only not
  # analysed, and does not stop the group's other comparisons.
  if (length(non_blank) > 0 && all(vapply(non_blank, function(d) length(d$no_id) == d$n_samples, logical(1)))) {
    stop("Column '", opt$subjectID, "' (config key subjectID) has no value for any sample in the comparisons of ",
         opt$category, ". paired_diff needs the subject of each sample: fill in that column in the mapping file, or set ",
         "subjectID to the column that names the subject (for example the patient).", call. = FALSE)
  }
  no_id = unique(unlist(lapply(non_blank, function(d) d$no_id)))
  # Between-subject only if no sample was left out: samples with no subject or no reads could be why nothing is paired.
  between = length(non_blank) > 0 &&
    all(vapply(non_blank, function(d) d$n_paired == 0 && !length(paired_left_out_samples(d)), logical(1)))
  stop("paired_diff cannot analyse ", opt$category, ": in none of its comparisons do 2 or more subjects have samples in ",
       "both groups, so there is no within-subject difference to test.",
       if (between) paste0(" Column '", opt$category, "' does not vary within subjects: use the diff target for this grouping.") else "",
       if (length(no_id)) paste0(" ", length(no_id), " of its samples have no value in the subject column ", opt$subjectID,
                                 ", so they were left out: ", .show_ids(no_id), ". If they come from subjects with samples ",
                                 "in another group, fill in their subject in the mapping file.") else "",
       " paired_diff is for groups sampled on the same subjects (for example visits). Run it without ", opt$category,
       ", for example with --config 'group=[\"<column>\"]' naming only such columns; diff compares ", opt$category,
       " between subjects.", call. = FALSE)
}
left = any(grepl("^ *Left out of the ranking", lines))
lines = c(lines,
          if (left && ranked) paste("With --keep-going, the ranking goes on without the methods that are left out of it, and its plots name them. Their own tests of your data",
                                    "stop, with this reason and what to do in their logs, so paired_diff ends with an error."),
          if (left && !ranked) paste("None of the listed methods can be ranked, so there will be no ranking and no plots, and their own tests of your data stop.",
                                     "List a method that fits in paired_DA_tests, for example wil."),
          if (length(no_start)) "paired_diff does not start before the codes marked 'Remove from paired_DA_tests' are out of that list.",
          if (!left && !length(no_start)) "Every listed method fits the design of every analysed comparison.")
writeLines(lines, opt$output)
message(paste(lines, collapse = "\n"))
for (cmp in skipped) invisible(file.remove(file.path(opt$dir, paste0(cmp, c(".tsv", ".txt")))))
