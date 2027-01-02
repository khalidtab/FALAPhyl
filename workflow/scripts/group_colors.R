# The groups and the colors of the mapping file, for the scripts that draw the groups

# Every sample needs a group: ggplot2 draws an empty cell as a group without a name, vegan's tests count it as one, and NA stops some scripts with a message that does not say why.
# group, sample: the group and the ID of each sample; column: the name of the column of the groups
check_groups <- function(group, sample, column) {
  none <- sample[is.na(group) | grepl("^[[:space:]]*$", group, useBytes = TRUE)]   # useBytes: trimws() stops on an accent in a file that is not in UTF-8
  if (length(none)) stop("Samples without a group (column ", column, "): ", paste(head(none, 10), collapse = ", "), if (length(none) > 10) paste(" and", length(none) - 10, "more"),
                         ". Delete their rows in the mapping file.", call. = FALSE)
}

# The color of each group, for scale_color_manual(values = ) and the like: a vector with the names of the groups. ggplot2 then finds a
# color by the name of its group. Colors without names must stand in ggplot2's order of the groups, which is not that of dplyr::arrange()
# (capitals first), unique() (the order of the samples) or list.files().
# group, color, sample: the group, the color and the ID of each sample; columns: the names of the columns of the groups and of the colors.
# A group without a color stops: ggplot2 would draw it in gray, or not at all. A group with more than one gets that of most of its samples, and the log says so.
# One color can be written in several ways (red, #FF0000, #ff0000): the first of them in the file stands for all
group_colors <- function(group, color, sample, columns) {
  check_groups(group, sample, columns[1])
  color <- trimws(as.character(color)); color[!nzchar(color)] <- NA
  seen <- vapply(color, function(x) if (is.na(x)) NA_character_ else tryCatch(paste(grDevices::col2rgb(x, alpha = TRUE), collapse = " "), error = function(e) x), ""); color <- color[match(seen, seen)]   # a wrong name stops in ggplot2
  samples <- table(as.character(group), color)   # the number of samples of each group with each color
  none <- rownames(samples)[rowSums(samples) == 0]
  if (length(none)) stop("The mapping file has no color for these groups (column ", columns[2], "): ", paste(none, collapse = ", "), ". Write one in each of their rows, such as blue or #0072B2.", call. = FALSE)
  colors <- stats::setNames(colnames(samples)[max.col(samples, ties.method = "first")], rownames(samples))
  for (g in rownames(samples)[rowSums(samples > 0) > 1])
    print(paste0("The mapping file has more than one color for the group ", g, ": ", paste(colnames(samples)[samples[g, ] > 0], collapse = ", "), ". The plot has ", colors[g]))
  for (k in unique(colors[duplicated(colors)])) print(paste0("The groups ", paste(names(colors)[colors == k], collapse = ", "), " have the same color, ", k))
  colors
}
