# Helpers shared by beta_models.R and constrained_ordination.R (sourced, not run directly)

# Variables used by a model formula (right-hand side only), e.g. "condition + age" -> c("condition", "age")
model_vars <- function(rhs) all.vars(stats::as.formula(paste("~", rhs)))

# Read the mapping file; first column is the sample ID. Character columns become factors.
read_mapping <- function(file) {
  map <- read.delim(file, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  colnames(map)[1] <- "SampleID"
  map
}

# Validate the model against the mapping file, keep complete cases among `ids`.
# Returns list(map = complete-case mapping rows in the order of ids, ids = kept ids, n, dropped, header)
prepare_model <- function(map, ids, rhs, blocks = "", name = "", key = "beta_models") {
  if (is.null(rhs) || !nzchar(trimws(rhs))) stop("No model formula given (config key ", key, ": formula).", call. = FALSE)
  vars <- model_vars(rhs)
  need <- unique(c(vars, if (nzchar(blocks)) blocks))
  where <- paste0("config key ", key, if (nzchar(name)) paste0(" (model '", name, "')"), ": formula/blocks")
  absent <- setdiff(need, colnames(map))
  if (length(absent)) stop("Column '", paste(absent, collapse = "', '"), "' is not in the mapping file (", where, ").", call. = FALSE)
  unknown <- setdiff(ids, map$SampleID)
  if (length(unknown)) stop("Samples not found in the mapping file: ", paste(head(unknown, 5), collapse = ", "), call. = FALSE)
  map <- map[match(ids, map$SampleID), , drop = FALSE]
  rownames(map) <- map$SampleID
  ok <- complete.cases(map[, need, drop = FALSE])
  miss <- need[vapply(need, function(v) any(is.na(map[[v]])), logical(1))]
  header <- if (any(!ok)) sprintf("# n = %d (%d dropped: missing %s)", sum(ok), sum(!ok), paste(miss, collapse = ", ")) else sprintf("# n = %d", sum(ok))
  map <- map[ok, , drop = FALSE]
  for (v in names(map)) if (is.character(map[[v]])) map[[v]] <- factor(map[[v]])
  if (nrow(map) < 3) stop("Fewer than 3 complete samples remain for the model.", call. = FALSE)
  list(map = map, ids = rownames(map), n = nrow(map), vars = vars, header = header, keep = ok)
}

# Terms whose variables are all constant within every block: their permutation p-value is not valid
between_block_terms <- function(map, rhs, blocks) {
  if (!nzchar(blocks)) return(character())
  b <- map[[blocks]]
  labs <- attr(stats::terms(stats::as.formula(paste("~", rhs))), "term.labels")
  const <- function(v) all(tapply(map[[v]], b, function(x) length(unique(x)) <= 1))
  labs[vapply(labs, function(l) all(vapply(all.vars(str2lang(l)), const, logical(1))), logical(1))]
}

between_warning <- function(term, blocks)
  sprintf("WARNING: %s does not vary within blocks (%s); permutation p-value not valid", term, blocks)

# Restricted permutation design
perm_design <- function(map, blocks, perms) {
  if (nzchar(blocks)) permute::how(nperm = perms, blocks = map[[blocks]]) else permute::how(nperm = perms)
}
