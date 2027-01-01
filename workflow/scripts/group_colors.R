# The color of each group, for scale_color_manual(values = ) and the like: a vector with the names of the groups. ggplot2 then finds a
# color by the name of its group. Colors without names must stand in ggplot2's order of the groups, which is not that of dplyr::arrange()
# (capitals first), unique() (the order of the samples) or list.files().
# group, color: two columns of the mapping file. A group with more than one color gets that of most of its samples, and the log names it
group_colors <- function(group, color) {
  color <- trimws(as.character(color)); color[!nzchar(color)] <- NA
  samples <- table(as.character(group), color)   # the number of samples of each group with each color
  samples <- samples[rowSums(samples) > 0, , drop = FALSE]
  for (g in rownames(samples)[rowSums(samples > 0) > 1])
    print(paste0("The mapping file has more than one color for the group ", g, ": ", paste(colnames(samples)[samples[g, ] > 0], collapse = ", "), ". The plot has the one of most samples"))
  stats::setNames(colnames(samples)[max.col(samples, ties.method = "first")], rownames(samples))
}
