# Task 11e: config key reference_levels. Part 1: the helpers in workflow/scripts/model_utils.R (reference_levels_arg(),
# reference_value(), reference_order(), reference_left_out(), reference_in_formula(), validate_formula(refs = )), in
# process. Part 2: the formula consumers and paired alpha with --reference_levels. Part 3: the DA scripts (DAtest).
# Part 4: the parse-time checks (workflow/rules/reference_levels.py) and the rules' options (needs snakemake).
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("run_script")) source(file.path(root, "tests", "helpers.R"))
scripts <- file.path(root, "workflow", "scripts")
source(file.path(scripts, "model_utils.R"))
err_of <- function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
strip_env <- function(o) {                                       # formulas carry a fresh environment per call
  if (inherits(o, "formula")) attr(o, ".Environment") <- NULL
  if (is.list(o) && !is.data.frame(o)) o[] <- lapply(o, strip_env)
  o
}
tmp <- tempfile("t11e_"); dir.create(tmp)
map <- read_mapping(file.path(root, "tests", "data", "test.txt"))
map$smoker <- map$smoking == "yes"                              # a TRUE/FALSE column
notes_of <- function(v) grep("reference_levels", v$notes, value = TRUE)

# ---- 1a. the decoder: the bytes of each name and level survive (the text below is Python's quote(safe="") of them)
enc <- "condition=healthy&smoking%20status=no&%C3%84rzte=P%C3%A9riodontite&a%26b=x%3Dy&say%20%22hi%22=-lead&pct%25=100%25&plus%2B=a%2Bb&emoji=%F0%9F%A6%B7&trail%3D=ends%3D&"
d <- reference_levels_arg(enc)
hex <- function(s) vapply(s, function(x) paste(charToRaw(x), collapse = ""), "", USE.NAMES = FALSE)
expect(identical(hex(names(d)), c("636f6e646974696f6e", "736d6f6b696e6720737461747573", "c384727a7465", "612662", "7361792022686922",
                                  "70637425", "706c75732b", "656d6f6a69", "747261696c3d")), "1a: column names decoded byte for byte")
expect(identical(hex(unname(d)), c("6865616c746879", "6e6f", "50c3a972696f646f6e74697465", "783d79", "2d6c656164", "31303025", "612b62",
                                   "f09fa6b7", "656e64733d")), "1a: levels decoded byte for byte")
expect(length(reference_levels_arg("")) == 0 && length(reference_levels_arg(NULL)) == 0, "1a: empty option, no references")
expect(grepl("URL-encoded <column>=<level>& pairs", err_of(reference_levels_arg("condition=healthy&smoking"))), "1a: malformed option refused")

# ---- 1b. reference_value(), reference_order(), reference_left_out()
expect(identical(reference_value(c(1L, 2L, 10L), "02"), "2") && is.na(reference_value(c(1L, 2L), "x")), "1b: numbers by value")
expect(identical(reference_value(c(TRUE, FALSE), "t"), NA_character_) && identical(reference_value(c(TRUE, FALSE), "T"), "TRUE") &&
       identical(reference_value(c(TRUE, FALSE), "false"), "FALSE"), "1b: TRUE/FALSE as R reads it")
expect(identical(reference_value(factor(c("a", "b"), levels = c("b", "a", "z")), "z"), NA_character_), "1b: a factor by its levels in use")
expect(identical(reference_order(c("b", "A", "c"), "g", c(g = "c")), c("c", "A", "b")), "1b: reference first, then formula_levels()")
expect(identical(reference_order(c("b", "A"), "h", c(g = "c")), formula_levels(c("b", "A"))), "1b: unlisted column unchanged")
expect(identical(reference_order(c("b", "A"), "g", c(g = "c"), absent = "skip"), c("A", "b")), "1b: skip keeps formula_levels()")
expect(identical(reference_order(c(1L, 2L, 10L), "v", c(v = "02")), c("2", "1", "10")), "1b: numbers match by value")
expect(identical(reference_order(c(TRUE, FALSE), "s", c(s = "F")), c("FALSE", "TRUE")), "1b: F is FALSE in a TRUE/FALSE column")
expect(identical(err_of(reference_order(c("healthy", "gingivitis"), "condition", c(condition = "Healthy"), "where")),
                 "The reference level 'Healthy' of column 'condition' (config key reference_levels) is not among its values in the 2 samples used: gingivitis, healthy; did you mean 'healthy'? (where)."),
       "1b: an absent reference stops, naming the key, the column and its values")
expect(identical(err_of(reference_order(c(3, 1, NA), "visit", c(visit = "7"), "w", within = "the mapping file m.txt")),
                 "The reference level '7' of column 'visit' (config key reference_levels) is not among its values in the mapping file m.txt: 1, 3 (w)."),
       "1b: numbers listed in numeric order; within names the set")
expect(identical(reference_left_out(c("a", "b", "b"), "b", c(TRUE, FALSE, FALSE), data.frame(g = c("a", "b", "b"), age = c(1, NA, NA))),
                 "; its 2 samples were left out for missing values in age") &&
       identical(reference_left_out(c("a", "b"), "b", c(TRUE, TRUE), data.frame(g = c("a", "b"))), ""), "1b: the left-out clause")

# ---- 1c. without references, validate_formula() is unchanged
forms <- list(c("condition", "alpha"), c("condition * age", "alpha"), c("relevel(condition, ref = 'B') + age", "alpha"),
              c("factor(visit) + condition", "adonis2"), c("smoker + condition", "alpha"), c("C(condition, contr.sum)", "dbrda"),
              c("condition + (1 | subject_ID)", "alpha"), c("condition + Condition(age)", "adonis2"), c("poly(age, 2) + condition", "maaslin3"),
              c("visit + condition", "alpha"), c("interaction(condition, smoking)", "alpha"), c("ordered(condition) + age", "alpha"),
              c("condition + nosuch", "alpha"))
for (f in forms) {
  a <- tryCatch(validate_formula(f[1], map, f[2], "w"), error = conditionMessage)
  b <- tryCatch(validate_formula(f[1], map, f[2], "w", refs = reference_levels_arg("")), error = conditionMessage)
  c2 <- tryCatch(validate_formula(f[1], map, f[2], "w", refs = c(batch = "b1")), error = conditionMessage)   # a listed column the formula does not use
  expect(identical(strip_env(a), strip_env(b)) && identical(strip_env(a), strip_env(c2)), paste("1c: no listed column changes nothing for", f[1]))
}

# ---- 1d-1j. with references
v <- validate_formula("condition + age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(colnames(v$mm), c("(Intercept)", "conditionA", "conditionB", "age")) && identical(v$references, c(condition = "C")), "1d: C is the reference")
expect(identical(notes_of(v), "# NOTE: the reference level of condition is C (config key reference_levels)."), "1d: the NOTE names the reference")
m2 <- map; m2$age[m2$condition == "C"] <- NA                     # every C sample lacks age: C is not among the samples used
expect(grepl("^The reference level 'C' of column 'condition' \\(config key reference_levels\\) is not among its values in the [0-9]+ samples used: A, B; its 20 samples were left out for missing values in age \\(w\\)\\.$",
             err_of(validate_formula("condition + age", m2, "alpha", "w", refs = c(condition = "C")))), "1e: checked after the complete cases, saying why")
expect(grepl("^Column 'smoker' is TRUE/FALSE, .*write relevel\\(factor\\(smoker\\), ref = \"TRUE\"\\) instead of smoker",
             err_of(validate_formula("smoker + condition", map, "alpha", "w", refs = c(smoker = "TRUE")))), "1f: TRUE refused for a column used as it is")
v <- validate_formula("smoker + condition", map, "alpha", "w", refs = c(smoker = "false"))
expect(identical(notes_of(v), "# NOTE: the reference level of smoker is FALSE (config key reference_levels).") && "smokerTRUE" %in% colnames(v$mm), "1f: FALSE is accepted")
m3 <- map; m3$flag <- ifelse(m3$condition == "A", "TRUE", "unknown")   # a text column with the text TRUE among its values
v <- validate_formula("flag + age", m3, "alpha", "w", refs = c(flag = "TRUE"))
expect("# NOTE: the reference level of flag is TRUE (config key reference_levels)." %in% v$notes, "1f: a text column may take the text TRUE as its reference")
v <- validate_formula("relevel(factor(smoker), ref = 'TRUE') + condition", map, "alpha", "w", refs = c(smoker = "TRUE"))
expect(identical(notes_of(v), "# NOTE: the reference level of smoker is TRUE (config key reference_levels)."), "1f: the formula's own relevel() of a TRUE/FALSE column agrees")
v <- validate_formula("visit + condition", map, "alpha", "w", refs = c(visit = "2"))
expect(any(grepl("^# NOTE: visit is a number in this model, so it has no reference level", v$notes)) && !length(v$references), "1g: a number has no reference")
v <- validate_formula("factor(visit) + condition", map, "adonis2", "w", refs = c(visit = "2"))
expect(identical(notes_of(v), "# NOTE: factor(visit) puts 1 first, and this model uses it; config key reference_levels names 2 for visit."), "1g: factor() of a number keeps its order, with a NOTE")
v <- validate_formula("factor(visit) + condition", map, "adonis2", "w", refs = c(visit = "1"))
expect(identical(notes_of(v), "# NOTE: the reference level of visit is 1 (config key reference_levels)."), "1g: factor() of a number that agrees")
expect(grepl("^The reference level '7' of column 'visit' .* 1, 2, 3 \\(w\\)\\.$", err_of(validate_formula("poly(visit, 2) + condition", map, "adonis2", "w", refs = c(visit = "7")))),
       "1g: a number's level is checked wherever the formula uses the column")
for (f in c("poly(visit, 2) + condition", "log(visit) + condition", "visit:condition + condition")) {
  v <- validate_formula(f, map, "adonis2", "w", refs = c(visit = "2"))
  expect(any(grepl("^# NOTE: visit is a number in this model, so it has no reference level", v$notes)) && !length(v$references), paste("1g: a number in", f, "has no reference, with a NOTE"))
}
v <- validate_formula("relevel(condition, ref = 'B') + age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(notes_of(v), "# NOTE: relevel(condition, ref = \"B\") puts B first, and this model uses it; config key reference_levels names C for condition."), "1h: relevel() wins, with a NOTE")
v0 <- validate_formula("relevel(condition, ref = 'B') + age", map, "alpha", "w")
expect(identical(v$mm, v0$mm) && identical(levels(v$frame$condition), levels(v0$frame$condition)), "1h: a column only inside relevel() keeps the usual order of its other levels (B, A, C)")
expect(grepl("^The reference level 'D' of column 'condition'", err_of(validate_formula("relevel(condition, ref = 'B') + age", map, "alpha", "w", refs = c(condition = "D")))),
       "1h: the key's level of a column only inside relevel() is still checked")
v <- validate_formula("relevel(condition, ref = 'B') + condition:age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(levels(v$frame$condition), c("C", "A", "B")), "1h: a column also used outside relevel() follows the key")
v <- validate_formula("factor(condition) + age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(colnames(v$mm)[2:3], c("factor(condition)A", "factor(condition)B")) && identical(v$references, c(condition = "C")), "1h: factor() of a listed text column follows the key")
for (f in c("C(condition, contr.sum)", "C(condition, contr.treatment(3, base = 3))", "ordered(condition)")) {
  v0 <- validate_formula(paste(f, "+ age"), map, "alpha", "w"); v <- validate_formula(paste(f, "+ age"), map, "alpha", "w", refs = c(condition = "C"))
  expect(identical(v$mm, v0$mm) && length(notes_of(v)) == 1 && grepl(sprintf("^# NOTE: %s (gives condition its own contrasts|treats the levels of condition as an order)", gsub("([().])", "\\\\\\1", f)), notes_of(v)) &&
         !length(v$references), paste("1i:", f, "keeps the usual order of the levels, with a NOTE"))
}
v <- validate_formula("condition + (1 | subject_ID)", map, "alpha", "w", refs = c(subject_ID = "nosuch", condition = "B"))
expect(identical(v$references, c(condition = "B")) && identical(levels(v$frame$subject_ID), formula_levels(map$subject_ID)), "1j: a grouping-only column is not affected (nor checked)")
v <- validate_formula("condition + (1 + condition | subject_ID)", map, "alpha", "w", refs = c(condition = "B"))
expect(identical(levels(v$frame$condition), c("B", "A", "C")), "1j: a random slope's column follows the key")
# ---- 1k. (fix round 1, ruling 8) a function that reads the order of a listed column's levels keeps their usual order
# in the whole formula, with a NOTE, as C() and ordered() do; one that reads the text (==, %in%, grepl()) does not block
# the key
ord_note <- function(call) sprintf("# NOTE: %s depends on the order of the levels of condition, so this model keeps their usual order (README \"Model formulas\") rather than putting C first, as config key reference_levels does elsewhere.", call)
for (f in list(c("as.numeric(condition) + age", "as.numeric(condition)"), c("as.integer(condition) + age", "as.integer(condition)"),
               c("as.double(condition) + age", "as.double(condition)"), c("unclass(condition) + age", "unclass(condition)"),
               c("xtfrm(condition) + age", "xtfrm(condition)"), c("rank(condition) + age", "rank(condition)"), c("order(condition) + age", "order(condition)"),
               c("ifelse(age > 50, condition, 'none') + age", "ifelse(age > 50, condition, \"none\")"),
               c("base::as.numeric(condition) + condition:age", "base::as.numeric(condition)"), c("I(as.numeric(condition)) + condition:age", "as.numeric(condition)"),
               c("as.numeric(factor(condition)) + condition:age", "as.numeric(factor(condition))"),
               c("as.numeric(relevel(condition, ref = 'B')) + condition:age", "as.numeric(relevel(condition, ref = \"B\"))"),
               c("as.numeric(interaction(condition, smoking)) + age", "as.numeric(interaction(condition, smoking))"),
               c("factor(condition, labels = c('x', 'y', 'z')) + age", "factor(condition, labels = c(\"x\", \"y\", \"z\"))"),
               c("(condition == levels(condition)[1]) + age", "levels(condition)"))) {
  v0 <- validate_formula(f[1], map, "alpha", "w"); v <- validate_formula(f[1], map, "alpha", "w", refs = c(condition = "C"))
  expect(identical(v$mm, v0$mm) && identical(levels(v$frame$condition), c("A", "B", "C")) && identical(notes_of(v), ord_note(f[2])) && !length(v$references),
         paste("1k:", f[1], "keeps the usual order of condition in the whole formula, with a NOTE that names", f[2]))
}
v <- validate_formula("as.numeric(factor(condition, levels = c('B', 'A', 'C'))) + condition:age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(levels(v$frame$condition), c("C", "A", "B")) && identical(notes_of(v), "# NOTE: the reference level of condition is C (config key reference_levels)."),
       "1k: as.numeric() of factor(x, levels = ...) reads the formula's own order: the key applies to the other use")
for (f in c("(condition == 'A') + condition:age", "I(condition %in% c('A', 'B')) + condition:age", "grepl('A', condition) + condition:age",
            "ifelse(condition == 'C', 1, 0) + condition:age", "as.numeric(as.character(condition) == 'B') + condition:age",
            "ifelse(age > 50, as.character(condition), 'none') + condition:age")) {
  v <- validate_formula(f, map, "alpha", "w", refs = c(condition = "C"))
  expect(identical(levels(v$frame$condition), c("C", "A", "B")) && identical(notes_of(v), "# NOTE: the reference level of condition is C (config key reference_levels)."),
         paste("1k:", f, "reads the text of condition: no NOTE of order, and the key applies to condition:age"))
}
v0 <- validate_formula("(condition == 'A') + age", map, "alpha", "w"); v <- validate_formula("(condition == 'A') + age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(v$mm, v0$mm) && !length(notes_of(v)) && !length(v$references), "1k: a comparison only: the model without the key, and no NOTE")
v <- validate_formula("as.numeric(visit) + condition", map, "alpha", "w", refs = c(visit = "2"))
expect(length(notes_of(v)) == 1 && grepl("^# NOTE: visit is a number in this model, so it has no reference level", notes_of(v)), "1k: as.numeric() of a number: the NOTE of a number only")
v0 <- validate_formula("as.numeric(smoker) + condition", map, "alpha", "w"); v <- validate_formula("as.numeric(smoker) + condition", map, "alpha", "w", refs = c(smoker = "TRUE"))
expect(identical(v$mm, v0$mm) && !length(notes_of(v)), "1k: as.numeric() of a TRUE/FALSE column (TRUE and FALSE inside a function): no NOTE, the model without the key")
pf <- parse_formula("as.numeric(condition) + age", colnames(map), "maaslin3", "w", map)
expect(identical(reference_in_formula(pf, c(condition = "C"), map)$refs, setNames(character(), character())) &&
       identical(reference_in_formula(pf, c(condition = "C"), map)$notes, ord_note("as.numeric(condition)")), "1k: reference_in_formula() with the samples (clinical_association's call)")
# (fix round 2) the order is read inside the first argument of relevel() too, by an index ([ with the column or a factor
# in its order: its codes) and by as.vector() with a numeric mode; an index by the text, an index that is not the
# column, and as.vector() of the text do not block the key, and relevel() of the column itself still follows the key
# outside relevel()
for (f in list(c("relevel(factor(as.numeric(condition)), ref = '2') + condition:age", "as.numeric(condition)"),
               c("relevel(factor(as.numeric(condition)), ref = '2') + age", "as.numeric(condition)"),
               c("c(0, 1, 5)[condition] + condition:age", "c(0, 1, 5)[condition]"), c("c(0, 1, 5)[condition] + age", "c(0, 1, 5)[condition]"),
               c("c(0, 1, 5)[factor(condition)] + age", "c(0, 1, 5)[factor(condition)]"),
               c("as.vector(condition, 'numeric') + condition:age", "as.vector(condition, \"numeric\")"),
               c("as.vector(mode = 'integer', x = condition) + age", "as.vector(mode = \"integer\", x = condition)"))) {
  v0 <- validate_formula(f[1], map, "alpha", "w"); v <- validate_formula(f[1], map, "alpha", "w", refs = c(condition = "C"))
  expect(identical(v$mm, v0$mm) && identical(levels(v$frame$condition), c("A", "B", "C")) && identical(notes_of(v), ord_note(f[2])) && !length(v$references),
         paste("1k (fix round 2):", f[1], "keeps the usual order of condition in the whole formula, with a NOTE that names", f[2]))
}
for (f in c("c(A = 0, B = 1, C = 5)[as.character(condition)] + condition:age", "(as.vector(condition) == 'A') + condition:age",
            "as.numeric(as.vector(condition, 'character') == 'B') + condition:age", "cbind(age, age)[, 1] + condition:age")) {
  v <- validate_formula(f, map, "alpha", "w", refs = c(condition = "C"))
  expect(identical(levels(v$frame$condition), c("C", "A", "B")) && identical(notes_of(v), "# NOTE: the reference level of condition is C (config key reference_levels)."),
         paste("1k (fix round 2):", f, "does not read the order of condition: no NOTE of order, and the key applies to condition:age"))
}
v <- validate_formula("relevel(factor(condition), ref = 'B') + condition:age", map, "alpha", "w", refs = c(condition = "C"))
expect(identical(levels(v$frame$condition), c("C", "A", "B")) &&
       identical(notes_of(v), c("# NOTE: relevel(factor(condition), ref = \"B\") puts B first, and this model uses it; config key reference_levels names C for condition.",
                                "# NOTE: the reference level of condition is C (config key reference_levels).")),
       "1k (fix round 2): relevel() of the column itself (through factor()) still follows the key outside relevel(), with N3 and N1")

# ---- 2. the formula consumers and paired alpha, without and with --reference_levels
dat <- file.path(root, "tests", "data")
svgl <- nzchar(system.file(package = "svglite", lib.loc = c(if (nzchar(test_lib)) test_lib, .libPaths())))   # svglite writes the plots' text
set.seed(11)
ids <- map$SampleID
shannon <- file.path(tmp, "shannon.tsv"); dist_f <- file.path(tmp, "dist.tsv")
write.table(data.frame(Samples = ids, Shannon = round(rnorm(length(ids), 3, 0.4) + (map$condition == "B") * 0.5, 4)), shannon, sep = "\t", quote = FALSE, row.names = FALSE)
X <- matrix(rnorm(length(ids) * 8), length(ids)); X[map$condition == "C", 1:3] <- X[map$condition == "C", 1:3] + 1.2
D <- as.matrix(dist(X)); dimnames(D) <- list(ids, ids); write.table(D, dist_f, sep = "\t", quote = FALSE, col.names = NA)
runs <- list(
  lmm = function(o, ...) run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(shannon), "-m", shQuote(file.path(dat, "test.txt")), "--formula='condition * smoking + age'", "--random=", "-n", "main", "-o", shQuote(o), ...)),
  bm = function(o, ...) run_script(file.path(scripts, "beta_models.R"), c("-i", shQuote(dist_f), "-m", shQuote(file.path(dat, "test.txt")), "--formula='condition + age'", "-b", "onedf", "-k", "''", "-K", "unset", "-u", "''", "-p", "99", "-n", "main", "-o", shQuote(o), ...)),
  co = function(o, ...) run_script(file.path(scripts, "constrained_ordination.R"), c("-t", "dbrda", "-i", shQuote(dist_f), "-m", shQuote(file.path(dat, "test.txt")), "--formula='condition + age'", "-k", "''", "-K", "unset", "-u", "''", "-p", "19", "-n", "main", "-o", shQuote(o), "-s", shQuote(sub("\\.txt$", ".svg", o)), ...)),
  cl = function(o, ...) run_script(file.path(scripts, "clinical_association.R"), c("-i", shQuote(file.path(dat, "test.tsv")), "-m", shQuote(file.path(dat, "test.txt")), "-v", "condition", "--covariates=age", "--random_effect=", "-p", "0.1", "-o", shQuote(o), "-s", shQuote(sub("\\.[a-z]+$", ".svg", o)), ...)))
for (k in names(runs)) {
  o0 <- file.path(tmp, paste0(k, "0.txt")); o1 <- file.path(tmp, paste0(k, "1.txt")); o2 <- file.path(tmp, paste0(k, "2.txt"))
  r0 <- runs[[k]](o0); r1 <- runs[[k]](o1, "--reference_levels="); r2 <- runs[[k]](o2, "--reference_levels='condition=C&smoking=yes&'")
  expect(r0$status == 0 && r1$status == 0 && r2$status == 0, paste("2:", k, "failed:", paste(c(r0$stderr, r2$stderr), collapse = " ")))
  expect(identical(readLines(o0), readLines(o1)), paste("2:", k, "an empty --reference_levels changes nothing"))
  out <- readLines(o2); note <- "# NOTE: the reference level of condition is C (config key reference_levels)."
  if (k == "lmm") expect(any(startsWith(out, "conditionA\t")) && any(startsWith(out, "smokingno\t")) && note %in% out &&
                         all(c("A - C", "B - C", "A - B", "no - yes") %in% sub("\t.*", "", out)) && !any(grepl("^(C - A|C - B|B - A|yes - no)\t", out)) &&
                         all(c("A - B", "A - C", "B - C", "no - yes") %in% sub("\t.*", "", readLines(o0))),
                         "2: alpha_lmm relative to C and yes; the pairs with the reference read other - reference, as the coefficients; A - B as without the key")
  if (k == "bm") expect(any(startsWith(out, "conditionA\t")) && any(startsWith(out, "conditionB\t")) && note %in% out, "2: beta_models onedf rows relative to C")
  if (k == "co") {                                               # the colours of the points (svglite writes them) do not change with the key
    fills <- function(o) { x <- readLines(sub("\\.txt$", ".svg", o), warn = FALSE); sub(".*fill: *(#[0-9A-Fa-f]{6}).*", "\\1", unlist(regmatches(x, gregexpr("<circle[^>]*>", x)))) }
    sv2 <- readLines(sub("\\.txt$", ".svg", o2), warn = FALSE)
    expect(note %in% out && (!svgl || (length(fills(o0)) > 0 && identical(fills(o0), fills(o2)) && any(grepl("Reference levels (config key reference_levels): condition C", sv2, fixed = TRUE)))),
           "2: dbRDA names the reference, in its table and plot; the plot keeps the colours")
  }
  if (k == "cl") expect(setequal(unique(read.delim(o2)$contrast), c("A vs C", "B vs C")) && any(grepl("reference level of condition is C", r2$stderr)), "2: clinical contrasts name C")
}
r <- runs$lmm(file.path(tmp, "lmm3.txt"), "--reference_levels='condition=C&'")   # smoking is not listed: its pair keeps emmeans' first - second
out <- sub("\t.*", "", readLines(file.path(tmp, "lmm3.txt")))
expect(r$status == 0 && all(c("A - C", "B - C", "A - B", "no - yes") %in% out) && !any(c("yes - no", "C - A") %in% out), "2: alpha_lmm turns only the listed column's pairs")
r <- runs$lmm(file.path(tmp, "x.txt"), "--reference_levels='condition=D&'")
expect(r$status != 0 && any(grepl("The reference level 'D' of column 'condition' (config key reference_levels) is not among its values", r$stderr, fixed = TRUE)), "2: absent reference stops alpha_lmm")
rl <- function(o, ...) run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(shannon), "-m", shQuote(file.path(dat, "test.txt")), "--formula='relevel(condition, ref = \"C\") + age'",
                                  "--random=", "-n", "main", "-o", shQuote(o), ...))
r0 <- rl(file.path(tmp, "rl0.txt")); r2 <- rl(file.path(tmp, "rl2.txt"), "--reference_levels='condition=C&'")
expect(r0$status == 0 && r2$status == 0 && any(grepl("^C - A\t", readLines(file.path(tmp, "rl0.txt")))) && any(grepl("^A - C\t", readLines(file.path(tmp, "rl2.txt")))) &&
       !any(grepl("^C - A\t", readLines(file.path(tmp, "rl2.txt")))), "2: alpha_lmm, a relevel() that names the key's level reads other - reference too (and C - A without the key, as in 11d)")
rb <- function(o, ...) run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(shannon), "-m", shQuote(file.path(dat, "test.txt")), "--formula='relevel(condition, ref = \"B\") + age'",
                                  "--random=", "-n", "main", "-o", shQuote(o), ...))
r0 <- rb(file.path(tmp, "rb0.txt")); r2 <- rb(file.path(tmp, "rb2.txt"), "--reference_levels='condition=C&'")
l0 <- readLines(file.path(tmp, "rb0.txt")); l2 <- readLines(file.path(tmp, "rb2.txt"))
expect(r0$status == 0 && r2$status == 0 && identical(l0, l2[!grepl("config key reference_levels", l2)]) && sum(grepl("config key reference_levels names C", l2)) == 1,
       "2: alpha_lmm, a relevel() that names another level: the results without the key, and a NOTE")
# next to condition itself (in condition:age), the pairs of that relevel() keep emmeans' first - second, in condition's order
r <- run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(shannon), "-m", shQuote(file.path(dat, "test.txt")), "--formula='relevel(condition, ref = \"B\") + condition:age'",
                "--random=", "-n", "main", "-o", shQuote(file.path(tmp, "rb3.txt")), "--reference_levels='condition=C&'"))
out <- sub("\t.*", "", readLines(file.path(tmp, "rb3.txt")))
expect(r$status == 0 && all(c("C C - A A", "C C - B B", "A A - B B", "A - C", "B - C", "A - B") %in% out) && !any(c("A A - C C", "B B - C C", "C - A", "C - B") %in% out),
       paste("2: alpha_lmm: only the pairs of condition read other - reference:", paste(grep(" - ", out, value = TRUE), collapse = ", ")))
r <- run_script(file.path(scripts, "clinical_association.R"), c("-i", shQuote(file.path(dat, "test.tsv")), "-m", shQuote(file.path(dat, "test.txt")), "-v", "condition",
                "--formula='ordered(condition) + age'", "--covariates=", "--random_effect=", "-p", "0.1", "-o", shQuote(file.path(tmp, "clo.tsv")), "-s", shQuote(file.path(tmp, "clo.svg")),
                "--reference_levels='condition=C&'"))
expect(r$status == 0 && setequal(unique(read.delim(file.path(tmp, "clo.tsv"))$contrast), c("B vs A", "C vs B")) &&
       any(grepl("ordered(condition) treats the levels of condition as an order", r$stderr, fixed = TRUE)), "2: clinical ordered() keeps the usual order, with a NOTE")
mtf <- file.path(tmp, "tf.txt"); mtf_d <- read.delim(file.path(dat, "test.txt"), check.names = FALSE); mtf_d$smoker <- mtf_d$smoking == "yes"
write.table(mtf_d, mtf, sep = "\t", quote = FALSE, row.names = FALSE)
r <- run_script(file.path(scripts, "clinical_association.R"), c("-i", shQuote(file.path(dat, "test.tsv")), "-m", shQuote(mtf), "-v", "smoker", "--covariates=", "--random_effect=",
                "-p", "0.1", "-o", shQuote(file.path(tmp, "tf.tsv")), "-s", shQuote(file.path(tmp, "tf.svg")), "--reference_levels='smoker=TRUE&'"))
expect(r$status != 0 && any(grepl("a TRUE/FALSE clinical variable gets FALSE as its reference level, so the reference level TRUE that config key reference_levels names for it cannot apply: recode the column as text (e.g. no/yes) to choose its reference (config key clinical_association: variables).", r$stderr, fixed = TRUE)),
       "2: the TRUE/FALSE clinical variable: only the text remedy")
# The key on the landed 11d (fix round 4): each clinical grouping is a factor column of its own (R<k>_), which keeps
# as_grouping()'s order whatever the key names (ruling 3); numbers stay numbers; '- 1' and offsets get their NOTE; a
# comparison goes to vegan in brackets
sub12 <- file.path(tmp, "sub12.tsv"); writeLines(head(readLines(file.path(dat, "test.tsv")), 14), sub12)   # 12 features
m11 <- file.path(tmp, "m11.txt"); m11_d <- read.delim(file.path(dat, "test.txt"), check.names = FALSE); m11_d$smoker <- m11_d$smoking == "yes"
m11_d$smoking2 <- ifelse(m11_d$smoking == "yes", "a_yes", "no")   # smoking, with yes first in the usual order
write.table(m11_d, m11, sep = "\t", quote = FALSE, row.names = FALSE)
cl11 <- function(o, v, f, ...) run_script(file.path(scripts, "clinical_association.R"), c("-i", shQuote(sub12), "-m", shQuote(m11), "-v", v, shQuote(paste0("--formula=", f)),
                                          "--random_effect=", "-p", "0.1", "-o", shQuote(file.path(tmp, o)), "-s", shQuote(file.path(tmp, sub("\\.tsv$", ".svg", o))), ...))
same_tsv <- function(a, b) identical(readLines(file.path(tmp, a)), readLines(file.path(tmp, b)))
r2 <- cl11("clg2.tsv", "condition", "smoking + (1 | subject_ID:smoking)", "--reference_levels='smoking=yes&'")
rs <- cl11("clgs.tsv", "condition", "smoking2 + (1 | subject_ID:smoking)")   # the fixed term in the key's order, the grouping in the usual one
expect(r2$status == 0 && rs$status == 0 && same_tsv("clg2.tsv", "clgs.tsv") && any(grepl("reference level of smoking is yes (config key reference_levels)", r2$stderr, fixed = TRUE)),
       "2: clinical, a listed column also in a grouping: its fixed term follows the key, its grouping (R<k>_) keeps the usual order")
r0 <- cl11("cln0.tsv", "smoking", "visit + (1 | visit)"); r2 <- cl11("cln2.tsv", "smoking", "visit + (1 | visit)", "--reference_levels='visit=02&'")
expect(r0$status == 0 && r2$status == 0 && same_tsv("cln0.tsv", "cln2.tsv") &&
       any(grepl("NOTE: visit is a number in this model, so it has no reference level; config key reference_levels names 2 for it", r2$stderr, fixed = TRUE)),
       "2: clinical, a listed number as a term and as a grouping stays a number: the table without the key, and a NOTE")
r0 <- cl11("clt0.tsv", "condition", "smoker + (1 | smoker:subject_ID)"); r2 <- cl11("clt2.tsv", "condition", "smoker + (1 | smoker:subject_ID)", "--reference_levels='smoker=FALSE&'")
rt <- cl11("cltt.tsv", "condition", "smoker + (1 | smoker:subject_ID)", "--reference_levels='smoker=TRUE&'")
expect(r0$status == 0 && r2$status == 0 && same_tsv("clt0.tsv", "clt2.tsv") && any(grepl("reference level of smoker is FALSE (config key reference_levels)", r2$stderr, fixed = TRUE)) &&
       rt$status != 0 && any(grepl("Column 'smoker' is TRUE/FALSE, and a TRUE/FALSE column used as it is gets FALSE as its reference level", rt$stderr, fixed = TRUE)),
       "2: clinical, a listed TRUE/FALSE term, also in a grouping: FALSE is the reference as without the key (NOTE); TRUE stops")
lmo <- function(o, ...) run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(shannon), "-m", shQuote(file.path(dat, "test.txt")), "--formula='condition * smoking + offset(log(age)) - 1'",
                                   "--random=", "-n", "main", "-o", shQuote(file.path(tmp, o)), ...))
sect <- function(o, h) { x <- readLines(file.path(tmp, o)); i <- grep(h, x)[1]; e <- which(x == "" & seq_along(x) > i)[1]; if (is.na(i)) character() else x[(i + 1):(if (is.na(e)) length(x) else e - 1)] }
r0 <- lmo("lmo0.txt"); r2 <- lmo("lmo2.txt", "--reference_levels='condition=C&smoking=yes&'")
l0 <- readLines(file.path(tmp, "lmo0.txt")); l2 <- readLines(file.path(tmp, "lmo2.txt"))
expect(r0$status == 0 && r2$status == 0 && length(sect("lmo0.txt", "^## Type III")) > 1 && identical(sect("lmo0.txt", "^## Type III"), sect("lmo2.txt", "^## Type III")) &&
       any(grepl("^# NOTE: '- 1' removes the intercept, .* of its levels with smoking = no,", l0)) && any(grepl("^# NOTE: '- 1' removes the intercept, .* of its levels with smoking = yes,", l2)) &&
       all(c("# NOTE: the reference level of condition is C (config key reference_levels).", "# NOTE: the reference level of smoking is yes (config key reference_levels).") %in% l2),
       "2: alpha_lmm, '- 1' with an offset: the lm Type III tests as without the key, and the NOTE of '- 1' names the key's level of smoking")
cob <- function(o, ...) run_script(file.path(scripts, "constrained_ordination.R"), c("-t", "dbrda", "-i", shQuote(dist_f), "-m", shQuote(file.path(dat, "test.txt")), "--formula='(condition == \"A\") + age'",
                                   "-k", "''", "-K", "unset", "-u", "''", "-p", "19", "-n", "main", "-o", shQuote(file.path(tmp, o)), "-s", shQuote(file.path(tmp, sub("\\.txt$", ".svg", o))), ...))
fills_of <- function(o) { x <- readLines(file.path(tmp, sub("\\.txt$", ".svg", o)), warn = FALSE); sub(".*fill: *(#[0-9A-Fa-f]{6}).*", "\\1", unlist(regmatches(x, gregexpr("<circle[^>]*>", x)))) }
r0 <- cob("cob0.txt"); r2 <- cob("cob2.txt", "--reference_levels='condition=C&'")
expect(r0$status == 0 && r2$status == 0 && identical(readLines(file.path(tmp, "cob0.txt")), readLines(file.path(tmp, "cob2.txt"))) &&
       (!svgl || (length(fills_of("cob0.txt")) > 0 && identical(fills_of("cob0.txt"), fills_of("cob2.txt")))),
       "2: dbRDA, a listed column only inside a comparison (handed to vegan in brackets): the table, and the plot's colours, as without the key")
# paired alpha: in a pair with the reference, the other level is the first group (rank-biserial > 0: it is higher)
pa <- function(dir, ...) { dir.create(dir); run_script(file.path(scripts, "alpha_div_subjectlevel_nonparam.R"), c("-i", shQuote(shannon), "-g", "condition", "-m", shQuote(file.path(dat, "test.txt")), "-p", "subject_ID", "-o", shQuote(dir), ...)) }
r0 <- pa(file.path(tmp, "pa0")); r1 <- pa(file.path(tmp, "pa1"), "--reference_levels="); r2 <- pa(file.path(tmp, "pa2"), "--reference_levels='condition=B&'")
f0 <- sort(list.files(file.path(tmp, "pa0"))); f2 <- sort(list.files(file.path(tmp, "pa2")))
expect(r0$status == 0 && r1$status == 0 && r2$status == 0, paste("2: paired alpha failed:", paste(r2$stderr, collapse = " ")))
expect(identical(f0, sort(list.files(file.path(tmp, "pa1")))) && all(vapply(f0, function(f) identical(readLines(file.path(tmp, "pa0", f)), readLines(file.path(tmp, "pa1", f))), logical(1))),
       "2: paired alpha, an empty --reference_levels changes nothing")
expect(all(grepl("_B\\.svg$", f2[grepl("B", f2)])) && length(f2) == length(f0), paste("2: paired alpha, B is the second group of its pairs:", paste(f2, collapse = " ")))
sub_of <- function(dir) grep("Rank biserial effect size=", unlist(lapply(file.path(dir, list.files(dir, pattern = "\\.svg$")), readLines, warn = FALSE)), value = TRUE)
s0 <- sub_of(file.path(tmp, "pa0")); s2 <- sub_of(file.path(tmp, "pa2"))   # svglite writes the text; without it (grDevices::svg()) both are empty
expect(all(grepl("effect size=  -?[0-9.e+-]+</text>", s0)) && length(s0) == length(s2) &&
       (!length(s2) || (sum(grepl("0: A higher; reference B)</text>", s2, fixed = TRUE)) == 1 && sum(grepl("0: C higher; reference B)</text>", s2, fixed = TRUE)) == 1 &&
                        sum(grepl("; reference B)</text>", s2, fixed = TRUE)) == 2)),
       paste("2: paired alpha subtitles: as in 11d without the key; in the two pairs with B, the other level is higher when > 0:", paste(c(s0, s2), collapse = " | ")))
expect(effectsize::rank_biserial(c(5, 6, 7, 8), c(1, 2, 4, 3), paired = TRUE)$r_rank_biserial > 0, "2: rank-biserial > 0 when the first group is higher")
r <- pa(file.path(tmp, "pa3"), "--reference_levels='condition=Z&'")
expect(r$status != 0 && any(grepl("The reference level 'Z' of column 'condition' (config key reference_levels) is not among its values", r$stderr, fixed = TRUE)), "2: paired alpha stops on an absent reference")
# (fix round 1) a numeric column written with leading zeros (01, 02, 03): read_tsv() keeps it as text, the models'
# read_mapping() reads numbers; the key's level is matched by value in paired alpha too, and the files keep the text 01
mpad <- file.path(tmp, "visit01.txt"); mp_d <- read.delim(file.path(dat, "test.txt"), check.names = FALSE); mp_d$visit <- sprintf("%02d", mp_d$visit)
write.table(mp_d, mpad, sep = "\t", quote = FALSE, row.names = FALSE)
pv <- function(dir, ...) { dir.create(dir); run_script(file.path(scripts, "alpha_div_subjectlevel_nonparam.R"), c("-i", shQuote(shannon), "-g", "visit", "-m", shQuote(mpad), "-p", "subject_ID", "-o", shQuote(dir), ...)) }
r1 <- pv(file.path(tmp, "pv1"), "--reference_levels='visit=1&'"); r01 <- pv(file.path(tmp, "pv01"), "--reference_levels='visit=01&'"); r7 <- pv(file.path(tmp, "pv7"), "--reference_levels='visit=7&'")
f1 <- sort(list.files(file.path(tmp, "pv1")))
expect(r1$status == 0 && r01$status == 0 && identical(f1, c("02_01.svg", "02_03.svg", "03_01.svg")) && identical(f1, sort(list.files(file.path(tmp, "pv01")))) &&
       all(vapply(f1, function(f) identical(readLines(file.path(tmp, "pv1", f), warn = FALSE), readLines(file.path(tmp, "pv01", f), warn = FALSE)), logical(1))),
       paste("2: paired alpha, visit written 01, 02, 03: visit=1& names 01 as visit=01& does (the same plots), as in the models:", paste(c(f1, r1$stderr), collapse = " ")))
expect(r7$status != 0 && any(grepl("The reference level '7' of column 'visit' (config key reference_levels) is not among its values in the 60 samples used: 1, 2, 3 (paired_alpha).", r7$stderr, fixed = TRUE)),
       "2: paired alpha, an absent level of a numeric column: its values as the models list them")

# ---- 2, fix round 1 (ruling 8): as.numeric(condition) reads the order of the levels, so the output is the one without
# the key, plus the NOTE, in alpha_lmm, beta_models (adonis2 by margin), the dbRDA and clinical_association
fr <- list(
  lmm = function(o, f, ...) run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(shannon), "-m", shQuote(file.path(dat, "test.txt")), shQuote(paste0("--formula=", f)), "--random=", "-n", "main", "-o", shQuote(file.path(tmp, o)), ...)),
  bm = function(o, f, ...) run_script(file.path(scripts, "beta_models.R"), c("-i", shQuote(dist_f), "-m", shQuote(file.path(dat, "test.txt")), shQuote(paste0("--formula=", f)), "-b", "margin", "-k", "''", "-K", "unset", "-u", "''", "-p", "99", "-n", "main", "-o", shQuote(file.path(tmp, o)), ...)),
  co = function(o, f, ...) run_script(file.path(scripts, "constrained_ordination.R"), c("-t", "dbrda", "-i", shQuote(dist_f), "-m", shQuote(file.path(dat, "test.txt")), shQuote(paste0("--formula=", f)), "-k", "''", "-K", "unset", "-u", "''", "-p", "19", "-n", "main", "-o", shQuote(file.path(tmp, o)), "-s", shQuote(file.path(tmp, sub("\\.txt$", ".svg", o))), ...)))
for (k in names(fr)) {
  o0 <- paste0("an_", k, "0.txt"); o2 <- paste0("an_", k, "2.txt")
  r0 <- fr[[k]](o0, "as.numeric(condition) + age"); r2 <- fr[[k]](o2, "as.numeric(condition) + age", "--reference_levels='condition=C&'")
  l0 <- readLines(file.path(tmp, o0)); l2 <- readLines(file.path(tmp, o2)); nt <- ord_note("as.numeric(condition)")
  expect(r0$status == 0 && r2$status == 0 && length(l0) > 5 && identical(l0, l2[l2 != nt]) && sum(l2 == nt) == 1 && !any(grepl("reference level of condition is C", l2, fixed = TRUE)) &&
         (k != "co" || !svgl || (length(fills_of(o0)) > 0 && identical(fills_of(o0), fills_of(o2)))),
         paste("2:", k, "as.numeric(condition) keeps the usual order of condition: the output without the key, and its NOTE:", paste(c(r2$stderr, setdiff(l2, l0)), collapse = " | ")))
}
r0 <- cl11("cla0.tsv", "smoking", "as.numeric(condition) + age"); r2 <- cl11("cla2.tsv", "smoking", "as.numeric(condition) + age", "--reference_levels='condition=C&'")
expect(r0$status == 0 && r2$status == 0 && same_tsv("cla0.tsv", "cla2.tsv") && any(grepl(sub("^# ", "", ord_note("as.numeric(condition)")), r2$stderr, fixed = TRUE)) &&
       !any(grepl("reference level of condition is C", r2$stderr, fixed = TRUE)),
       "2: clinical, as.numeric(condition) keeps the usual order of condition: the table without the key, and the NOTE in the log")

# ---- 2, fix round 1: lmer. Satterthwaite's denominator df of a term with 2 or more df depend on which level is the
# reference, so with the key the Type III tests are taken from the model fitted in the usual order (they are the tests
# without the key), with a NOTE; the coefficients are relative to the key's levels. A random slope of a listed column
# has its random intercept at the reference level (the same model). With '- 1' the fit with the key's levels is kept,
# with a NOTE (fix round 2): condition is tested at smoking's reference level, so its test changes with the key (ruling
# 9), as with relevel(), and so can the denominator df of the other terms with 2 or more df.
# Inputs as the statistics review made them (grp4: 4 levels, unbalanced within subjects; site varies within subjects).
set.seed(20261222)
m4_d <- read.delim(file.path(dat, "test.txt"), check.names = FALSE); n4 <- nrow(m4_d)
m4_d$grp4 <- rep(c("p", "Q", "r", "s"), length.out = n4)[sample(n4)]
m4_d$site <- rep(c("L", "R", "L"), length.out = n4)
m4_d$site[m4_d$condition == "B"] <- ifelse(as.integer(sub("subj", "", m4_d$subject_ID[m4_d$condition == "B"])) %% 2 == 0, "R", "L")
m4 <- file.path(tmp, "m4.txt"); write.table(m4_d, m4, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
u4 <- rnorm(20, 0, 0.3)[as.integer(factor(m4_d$subject_ID))]
y4 <- 3 + c(A = 0, B = 0.5, C = -0.3)[m4_d$condition] + c(p = 0, Q = 0.25, r = -0.2, s = 0.4)[m4_d$grp4] + ifelse(m4_d$smoking == "yes", -0.2, 0) +
  ifelse(m4_d$condition == "B" & m4_d$smoking == "yes", 0.35, 0) + 0.01 * (ifelse(is.na(m4_d$age), 50, m4_d$age) - 50) + ifelse(m4_d$site == "R", 0.15, 0) + u4 + rnorm(n4, 0, 0.35)
sh4 <- file.path(tmp, "sh4.tsv"); write.table(data.frame(Samples = m4_d[[1]], Shannon = round(unname(y4), 5)), sh4, sep = "\t", quote = FALSE, row.names = FALSE)
l4 <- function(o, f, ...) run_script(file.path(scripts, "alpha_lmm.R"), c("-i", shQuote(sh4), "-m", shQuote(m4), shQuote(paste0("--formula=", f)), "--random=", "-n", "main", "-o", shQuote(file.path(tmp, o)), ...))
t3 <- "# NOTE: the Type III tests are taken from the same model fitted with the levels in their usual order, as without config key reference_levels, because the Satterthwaite denominator df of a term with 2 or more df depend on which level is the reference."
t3m <- "# NOTE: the Type III tests are those of the fit with the reference levels of config key reference_levels: with '- 1', the test of a factor can be taken at the other factors' reference levels (see the NOTE on '- 1'), and the Satterthwaite denominator df of a term with 2 or more df (and which column is aliased, if one is) depend on which level is the reference, so the tests can differ from those without the key."
r0 <- l4("g40.txt", "grp4 * smoking + age + (1 | subject_ID)"); r2 <- l4("g42.txt", "grp4 * smoking + age + (1 | subject_ID)", "--reference_levels='grp4=s&smoking=yes&'")
a0 <- sect("g40.txt", "^## Type III"); a2 <- sect("g42.txt", "^## Type III")
expect(r0$status == 0 && r2$status == 0 && length(a0) == 5 && identical(a0, a2) && sum(readLines(file.path(tmp, "g42.txt")) == t3) == 1 && !any(readLines(file.path(tmp, "g40.txt")) == t3) &&
       any(startsWith(sect("g42.txt", "^## Fixed-effect"), "grp4p:smokingno\t")) && any(startsWith(sect("g40.txt", "^## Fixed-effect"), "grp4s:smokingyes\t")),
       paste("2: alpha_lmm, lmer with the key: the Type III tests (grp4: 3 df) as without the key, with a NOTE; the coefficients relative to s and yes:", paste(c(a0, a2), collapse = " | ")))
r0 <- l4("s30.txt", "condition + site + (1 + site | subject_ID)"); r2 <- l4("s32.txt", "condition + site + (1 + site | subject_ID)", "--reference_levels='site=R&condition=B&'")
vc <- function(o, nm, col) as.numeric(strsplit(grep(paste0("^subject_ID\t", nm, "\t"), sect(o, "^## Random effects"), value = TRUE, fixed = FALSE), "\t")[[1]][col])
at_r <- function(o) vc(o, "\\(Intercept\\)", 3) + vc(o, "siteR", 3) + 2 * vc(o, "\\(Intercept\\), siteR", 5) * vc(o, "\\(Intercept\\)", 4) * vc(o, "siteR", 4)   # the variance at R, from the fit in the usual order
expect(r0$status == 0 && r2$status == 0 && identical(sect("s30.txt", "^## Type III"), sect("s32.txt", "^## Type III")) && sum(readLines(file.path(tmp, "s32.txt")) == t3) == 1 &&
       any(startsWith(sect("s32.txt", "^## Random effects"), "subject_ID\tsiteL\t")) && abs(vc("s32.txt", "\\(Intercept\\)", 3) / at_r("s30.txt") - 1) < 1e-3,
       "2: alpha_lmm, a random slope of a listed column: the Type III tests as without the key; the random intercept is the variance at the reference level R (the same model)")
r0 <- l4("m10.txt", "condition * smoking - 1 + (1 | subject_ID)"); r2 <- l4("m12.txt", "condition * smoking - 1 + (1 | subject_ID)", "--reference_levels='condition=C&smoking=yes&'")
rr <- l4("m1r.txt", "relevel(condition, ref = 'C') * relevel(smoking, ref = 'yes') - 1 + (1 | subject_ID)")
F_of <- function(o, t) as.numeric(strsplit(sect(o, "^## Type III")[startsWith(sect(o, "^## Type III"), paste0(t, "\t"))], "\t")[[1]][6])
m10 <- readLines(file.path(tmp, "m10.txt")); m12 <- readLines(file.path(tmp, "m12.txt"))
expect(r0$status == 0 && r2$status == 0 && rr$status == 0 && abs(F_of("m12.txt", "condition") / F_of("m10.txt", "condition") - 1) > 0.01 &&
       abs(F_of("m12.txt", "condition") / F_of("m1r.txt", "relevel(condition, ref = \"C\")") - 1) < 1e-6 && !any(m12 == t3) && sum(m12 == t3m) == 1 && !any(m10 == t3m) &&
       any(grepl("^# NOTE: '- 1' removes the intercept, .* of its levels with smoking = no,", m10)) && any(grepl("^# NOTE: '- 1' removes the intercept, .* of its levels with smoking = yes,", m12)),
       paste("2: alpha_lmm, lmer with '- 1': condition is tested at smoking's reference level (its NOTE names it), so its F changes with the key, as with relevel() (ruling 9), and a NOTE says the tests are those of the fit with the key's levels:",
             F_of("m10.txt", "condition"), F_of("m12.txt", "condition")))
# (fix round 2) the statistics re-review's case: with '- 1' the Type III tests are those of the fit with the key's levels,
# the same as the model written with relevel() without the key, with a NOTE; besides the test of the factor that takes
# over the intercept (smoking), the denominator df of the other terms with 2 or more df change (grp4's F does not)
num3 <- function(o) do.call(rbind, lapply(strsplit(sect(o, "^## Type III")[-1], "\t"), function(x) as.numeric(x[-1])))   # the Type III numbers, without the terms
DF_of <- function(o, t) as.numeric(strsplit(sect(o, "^## Type III")[startsWith(sect(o, "^## Type III"), paste0(t, "\t"))], "\t")[[1]][5])
r0 <- l4("x10.txt", "smoking * grp4 + age - 1 + (1 | subject_ID)"); r2 <- l4("x12.txt", "smoking * grp4 + age - 1 + (1 | subject_ID)", "--reference_levels='grp4=s&'")
rr <- l4("x1r.txt", "smoking * relevel(grp4, ref = 's') + age - 1 + (1 | subject_ID)")
x10 <- readLines(file.path(tmp, "x10.txt")); x12 <- readLines(file.path(tmp, "x12.txt"))
expect(r0$status == 0 && r2$status == 0 && rr$status == 0 && identical(dim(num3("x12.txt")), c(4L, 6L)) && isTRUE(all.equal(num3("x12.txt"), num3("x1r.txt"), tolerance = 1e-6)) &&
       abs(F_of("x12.txt", "grp4") / F_of("x10.txt", "grp4") - 1) < 1e-6 && abs(DF_of("x12.txt", "grp4") / DF_of("x10.txt", "grp4") - 1) > 1e-3 &&
       sum(x12 == t3m) == 1 && !any(x10 == t3m) && !any(x12 == t3),
       paste("2: alpha_lmm, lmer with '- 1' (fix round 2): the Type III tests are those of the fit with the key's levels, as with relevel(), with a NOTE; grp4's F as without the key, its denominator df not:",
             DF_of("x10.txt", "grp4"), DF_of("x12.txt", "grp4"), paste(c(r2$stderr, sect("x12.txt", "^## Type III")), collapse = " | ")))
# (fix round 2) '- 1' with an aliased column (batch takes over the intercept, and the columns of condition:smoking hold
# it as well): which column is aliased follows the key's levels, and so do the Type III tests, with the NOTE
r0 <- l4("y10.txt", "condition:smoking + batch - 1 + (1 | subject_ID)"); r2 <- l4("y12.txt", "condition:smoking + batch - 1 + (1 | subject_ID)", "--reference_levels='condition=C&smoking=yes&'")
y10 <- readLines(file.path(tmp, "y10.txt")); y12 <- readLines(file.path(tmp, "y12.txt"))
al <- function(x) sub("^# NOTE: (\\S+) is a combination of other columns of the model \\(aliased\\).*", "\\1", grep("^# NOTE: \\S+ is a combination of other columns of the model \\(aliased\\)", x, value = TRUE))
expect(r0$status == 0 && r2$status == 0 && identical(al(y10), "conditionC:smokingyes") && identical(al(y12), "conditionB:smokingno") &&
       length(sect("y12.txt", "^## Type III")) == 3 && !identical(sect("y10.txt", "^## Type III"), sect("y12.txt", "^## Type III")) && sum(y12 == t3m) == 1 && !any(y10 == t3m),
       paste("2: alpha_lmm, lmer with '- 1' and an aliased column (fix round 2): which column is aliased, and the Type III tests, follow the key's levels, with the NOTE:",
             paste(al(y10), collapse = ","), paste(al(y12), collapse = ","), paste(sect("y12.txt", "^## Type III"), collapse = " | ")))

# ---- 3. DA (DAtest): the reference first, the sign guards, the reference column, pairs without the reference
source(file.path(scripts, "da_custom_methods.R"))                # da_reference() in process: a pair without the reference keeps its order, numbers too
mv <- file.path(tmp, "mv.txt"); write.table(data.frame(SampleID = sprintf("V%d", 1:6), visit = c(1, 2, 10, 1, 2, 10), grp = c("a", "", "b", "a", "b", "")), mv, sep = "\t", quote = FALSE, row.names = FALSE)
fac <- function(x) as.factor(as.character(x))                     # the DA scripts' as.factor(as.character()) of the group column
g <- suppressMessages(da_reference(fac(c(2, 10, 2, 10)), "visit", "visit=1&", mv, scripts, "paired_diff"))
expect(identical(levels(g$vec), c("10", "2")) && g$listed, "3: a numeric pair without the reference keeps the scripts' as.factor() order (10 before 2, as in 11d)")
g <- suppressMessages(da_reference(fac(c(1, 10, 2, 2)), "visit", "smoking=no&visit=02&", mv, scripts, "paired_diff"))
expect(identical(levels(g$vec), c("2", "1", "10")), "3: a numeric reference is matched by value (02 is 2) and put first; the other levels keep their order; the key's other column is ignored")
expect(!da_reference(fac(c(1, 2)), "visit", "smoking=no&", mv, scripts, "paired_diff")$listed, "3: a key without the group column changes nothing")
hyphen <- file.path(tmp, "hyphen.txt"); writeLines(sub("visit", "run-batch", readLines(mv), fixed = TRUE), hyphen)   # another mapping file of mysample has run.batch, and `group` and the key name this one
g <- tryCatch(suppressMessages(da_reference(fac(c(1, 2)), "run.batch", "run.batch=2&", hyphen, scripts, "diff")), error = function(e) conditionMessage(e))
expect(is.list(g) && g$listed && identical(levels(g$vec), c("2", "1")), paste("3: the group column in R's spelling, as the split file has it:", if (is.character(g)) g else paste(levels(g$vec), collapse = ", ")))
expect(identical(err_of(da_reference(fac(c("a", "b")), "grp", "grp=c&", mv, scripts, "paired_diff")),
                 sprintf("The reference level 'c' of column 'grp' (config key reference_levels) is not among its values in the mapping file %s: a, b (paired_diff).", mv)),
       "3: blank cells of the mapping file are missing values, not a level")
if (nzchar(system.file(package = "DAtest", lib.loc = c(if (nzchar(test_lib)) test_lib, .libPaths())))) {   # the scripts run with the test library
  set.seed(7)
  cond <- rep(c("healthy", "Periodontitis", "gingivitis"), each = 6); sid <- sprintf("S%02d", 1:18); subj <- rep(sprintf("P%d", 1:6), 3)
  full <- file.path(tmp, "m.txt"); write.table(data.frame(SampleID = sid, condition = cond, subject = subj), full, sep = "\t", quote = FALSE, row.names = FALSE)
  lam <- matrix(30, 25, 18); lam[5:8, cond == "gingivitis"] <- 120
  cnt <- matrix(rpois(25 * 18, lam), 25, dimnames = list(paste0("f", 1:25), sid))
  pair <- function(p) {
    k <- cond %in% p; b <- file.path(tmp, paste0(p[1], "!", p[2]))
    write.table(t(cnt[, k]), paste0(b, ".tsv"), sep = "\t", quote = FALSE, col.names = NA)
    write.table(data.frame(condition = cond[k], subject = subj[k], row.names = sid[k]), paste0(b, ".txt"), sep = "\t", quote = FALSE, col.names = NA); b
  }
  b <- pair(c("gingivitis", "healthy"))
  key <- c("--reference_levels='subject=P1&condition=healthy&'", paste0("--reference_map=", shQuote(full)))   # the group column is not the first one listed
  da <- function(code, o, ..., script = "DA_test.R", bb = b, extra = character())
    run_script(file.path(scripts, script), c("-i", shQuote(paste0(bb, ".tsv")), "-m", shQuote(paste0(bb, ".txt")), "-c", "condition", "-s", "0", "-r", "0", "-a", "0",
                                             "-t", code, "-o", shQuote(o), extra, ...))
  col_of <- c(ttt = "log2FC", adx = "effect", adxs = "logFC", CPLM = "logFC")   # CPLM: Tweedieverse; ZICP, ZSCP and ZACP: the code of paired CPLM, below
  for (code in names(col_of)) {
    o0 <- file.path(tmp, paste0(code, "0.tsv")); o1 <- file.path(tmp, paste0(code, "1.tsv")); o2 <- file.path(tmp, paste0(code, "2.tsv"))
    r0 <- da(code, o0); r1 <- da(code, o1, "--reference_levels=", paste0("--reference_map=", shQuote(full))); r2 <- da(code, o2, key)
    expect(r0$status == 0 && r1$status == 0 && r2$status == 0, paste("3:", code, "failed:", paste(r2$stderr, collapse = " ")))
    expect(identical(readLines(o0), readLines(o1)), paste("3:", code, "without a reference the table is unchanged"))
    t0 <- read.delim(o0); t2 <- read.delim(o2); col <- col_of[[code]]
    expect(all(t2$reference == "healthy") && t2[[col]][t2$Feature == "f5"] > 0 && t0[[col]][t0$Feature == "f5"] < 0, paste("3:", code, "f5 (up in gingivitis) is positive relative to healthy"))
    expect(isTRUE(all.equal(t2$pval, t0$pval)), paste("3:", code, "the p-values do not change"))
    expect(identical(as.character(t2$ordering[t2$Feature == "f5"]), "gingivitis>healthy"), paste("3:", code, "ordering agrees with the sign"))
    if (code == "ttt") expect(any(grepl("Reference level of condition (config key reference_levels): healthy", r2$stderr, fixed = TRUE)), "3: the log names the reference")
  }
  r <- da("ttt", file.path(tmp, "typo.tsv"), "--reference_levels='condition=Healthy&'", paste0("--reference_map=", shQuote(full)))
  expect(r$status != 0 && any(grepl(sprintf("is not among its values in the mapping file %s: gingivitis, healthy, Periodontitis; did you mean 'healthy'? (diff).", full), r$stderr, fixed = TRUE)),
         "3: a misspelt reference stops the DA job, naming the mapping file")
  bo <- pair(c("gingivitis", "Periodontitis"))                    # a comparison without the reference keeps its order
  r0 <- da("ttt", file.path(tmp, "o0.tsv"), bb = bo); r2 <- da("ttt", file.path(tmp, "o2.tsv"), key, bb = bo)
  t0 <- read.delim(file.path(tmp, "o0.tsv")); t2 <- read.delim(file.path(tmp, "o2.tsv"))
  first <- levels(factor(c("gingivitis", "Periodontitis")))[1]    # the scripts' as.factor(), in this process's collation (theirs)
  expect(identical(t0, t2[names(t2) != "reference"]) && all(t2$reference == first) &&
         any(grepl(paste("this comparison does not include it, so the effects are relative to", first), r2$stderr, fixed = TRUE)), "3: a pair without the reference is unchanged but named")
  # paired (paired_diff refuses adx): adxs' and CPLM's signs, adxs' p-values (the same columns whatever level is first: J7)
  for (code in c("adxs", "CPLM")) {
    o0 <- file.path(tmp, paste0("p", code, "0.tsv")); o2 <- file.path(tmp, paste0("p", code, "2.tsv"))
    r0 <- da(code, o0, script = "DApair_test.R", extra = c("-u", "subject")); r2 <- da(code, o2, key, script = "DApair_test.R", extra = c("-u", "subject"))
    expect(r0$status == 0 && r2$status == 0, paste("3: paired", code, "failed:", paste(r2$stderr, collapse = " ")))
    t0 <- read.delim(o0); t2 <- read.delim(o2); col <- col_of[[code]]
    expect(t2[[col]][t2$Feature == "f5"] > 0 && isTRUE(all.equal(t2[[col]], -t0[[col]])) && all(t2$reference == "healthy"), paste("3: paired", code, "signs turned to the reference"))
    expect(identical(t2$ordering, ifelse(t2[[col]] > 0, "gingivitis>healthy", "healthy>gingivitis")), paste("3: paired", code, "ordering agrees with the signs"))
    expect(if (code == "adxs") identical(t2$pval, t0$pval) else isTRUE(all.equal(t2$pval, t0$pval)), paste("3: paired", code, "the same p-values"))
  }
} else skip("test_reference_levels.R part 3 (differential abundance)", "an R library with DAtest", "FALAPHYL_TEST_LIB")

# ---- 4. parse time (needs snakemake): the YAML shape, the column and level in the mapping files, the rules' options
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (nzchar(smk)) {
  wd <- file.path(tmp, "smk"); dir.create(file.path(wd, "data"), recursive = TRUE)
  file.symlink(file.path(root, "workflow"), file.path(wd, "workflow"))
  file.copy(file.path(root, "data", "falaphyl.yaml"), file.path(wd, "data"))
  file.copy(file.path(root, "tests", "data", "test.txt"), file.path(wd, "data", "test.txt"))
  file.create(file.path(wd, "data", "test.biom"))                # an empty biom: the dry runs only list the jobs
  smk_run <- function(args, extra) {                             # extra: a config overlay ("": none; Snakemake refuses an empty config file)
    y <- file.path(wd, "extra.yaml"); writeLines(extra, y)
    cmd <- sprintf("cd %s && %s -s workflow/snakefile %s --configfile %s %s 2>&1", shQuote(wd), shQuote(smk), args,
                   shQuote(file.path(root, "tests", "falaphyl_test.yaml")), if (any(nzchar(extra))) shQuote(y) else "")
    out <- suppressWarnings(system2("sh", c("-c", shQuote(cmd)), stdout = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = paste(out, collapse = "\n"))
  }
  bad <- list(c("reference_levels: {smoking: no}", "YAML read the level of column 'smoking' as the boolean false; write the level in quotes, exactly as the mapping file has it, e.g. smoking: \"no\" (or \"false\" or \"off\";"),
              c("reference_levels: {condition: 010}", "YAML read the level of column 'condition' as the number 8; write the level in quotes"),
              c("reference_levels: {condition:B}", "'condition:B' has no level; write a space after the colon, e.g. {condition: \"B\"}."),
              c("reference_levels: condition:B", "'condition:B' is one piece of text. Write a space after the colon and put the column on its own indented line:\n  reference_levels:\n       condition: \"B\"\n(on the command line: --config 'reference_levels={condition: \"B\"}')"),
              c("reference_levels: \"condition: B\"", "'condition: B' is one piece of text, because it is in quotes. Remove the quotes and put the column on its own indented line:"),
              c("reference_levels: {condition: [A, B]}", "the level of column 'condition' is a list; give one level, the reference"),
              c("reference_levels: {yes: \"no\"}", "YAML read a column name as the boolean true"),
              c("reference_levels: {condition: NA}", "the level of column 'condition' is NA"),
              c("reference_levels: {condition: \"A\\nb\"}", "the level 'A\\nb' of column 'condition' is blank or holds a tab or a line break. If it is like this in the mapping file, write it in one line and without tabs, there and in falaphyl.yaml."),
              c("reference_levels: {\"a\\nb\": x}", "the column name 'a\\nb' is blank or holds a tab or a line break. If it is like this in the mapping file, write it in one line and without tabs, there and in falaphyl.yaml."),
              c("reference_levels: condition", "must be a mapping of mapping-file columns to their reference level"),
              c("reference_levels: {Condition: B}", "names column 'Condition', which is not in the mapping file data/test.txt (did you mean 'condition'?)"),
              c("reference_levels: {condition: b}", "column 'condition' has no value 'b' in the mapping file data/test.txt (its values: A, B, C). Values are matched exactly, spaces and case included: did you mean 'B'?"),
              c("reference_levels: {condition: severe}", "column 'condition' has no value 'severe' in the mapping file data/test.txt (its values: A, B, C). Values are matched exactly, spaces, line breaks and case included."),
              c("reference_levels: {visit: \"7\"}", "column 'visit' has no value '7' in the mapping file data/test.txt (its values: 1, 2, 3)."))
  for (b in bad) {
    s <- smk_run("--list", b[1])
    expect(s$status != 0 && grepl(b[2], s$out, fixed = TRUE), paste("4:", b[1], "must stop Snakemake:", s$out))
  }
  # QIIME 2's row of column types is no sample, and a tab at the end of every line gives no column: left out, as in the scripts
  mf <- file.path(wd, "data", "test.txt"); plain <- readLines(mf); types <- c("#q2:types", rep("categorical", lengths(strsplit(plain[1], "\t")) - 1))
  writeLines(paste0(append(plain, paste(types, collapse = "\t"), 1), "\t"), mf)
  s <- smk_run("--list", "reference_levels: {visit: \"02\"}")
  expect(s$status == 0, paste("4: 02 is 2 in a numeric column, also below a row of column types:", s$out))
  for (b in list(c("reference_levels: {condition: categorical}", "(its values: A, B, C)"),
                 c("reference_levels: {Condition: B}", "its columns are: Env, SourceSink, age, "))) {
    s <- smk_run("--list", b[1])
    expect(s$status != 0 && grepl(b[2], s$out, fixed = TRUE), paste("4: with a row of column types,", b[1], "must stop Snakemake:", s$out))
  }
  writeLines(plain, mf)
  s <- smk_run("--list", "reference_levels: {condition: \"B\", smoking: \"no\", visit: \"02\", batch: \"\"}")
  expect(s$status == 0 && grepl("Config key reference_levels: column 'batch' has no level (null or \"\"), so it keeps the usual order of its levels.", s$out, fixed = TRUE),
         paste("4: a valid key must parse (02 is 2 in a numeric column), and an unset column is reported:", s$out))
  refs <- "reference_levels: {condition: \"B\", smoking: \"no\", subject_ID: \"subj01\"}"
  s <- smk_run("-n -p --cores 1 alpha_lmm clinical beta_models constrained_ordination paired_alpha", c(refs, "clinical_association: {covariates: [age, smoking], random_effect: subject_ID, formula: \"\"}"))
  cmds <- function(script) regmatches(s$out, gregexpr(sprintf("%s [^\n]*", script), s$out))[[1]]
  arg <- function(x) unique(sub(".*--reference_levels=(\\S*) .*", "\\1", x))
  expect(s$status == 0 && identical(arg(cmds("alpha_lmm\\.R")), "'condition=B&'"), paste("4: alpha_lmm gets only its formula's columns:", s$out))
  expect(identical(arg(cmds("beta_models\\.R")), "'condition=B&smoking=no&'") && identical(arg(cmds("constrained_ordination\\.R")), "'condition=B&smoking=no&'"), "4: beta models get their formula's columns")
  expect(setequal(arg(cmds("clinical_association\\.R")), c("'condition=B&smoking=no&'", "'smoking=no&'")), "4: clinical gets the variable and covariates, not the random effect")
  expect(identical(arg(cmds("alpha_div_subjectlevel_nonparam\\.R")), "'condition=B&'"), "4: paired alpha gets its group column")
  expect(any(grepl("-v condition --formula= --covariates=age,smoking --random_effect=subject_ID -p 0.1 -o ", cmds("clinical_association\\.R"), fixed = TRUE)), "4: clinical's options before it are as in 11d")
  s <- smk_run("-n -p --cores 1 clinical", refs)   # with the test config's formula, every listed column of the formula
  expect(s$status == 0 && setequal(arg(cmds("clinical_association\\.R")), c("'condition=B&smoking=no&subject_ID=subj01&'", "'smoking=no&subject_ID=subj01&'")) &&
         sum(grepl(" --formula='age + smoking + (1 | subject_ID)' --covariates= --random_effect= ", cmds("clinical_association\\.R"), fixed = TRUE)) == 2, paste("4: clinical gets the columns of its formula:", s$out))
  # diff and paired_diff know a column such as run-batch only by R's spelling, run.batch. They would leave its reference level out, and nothing would say so
  writeLines(sub("\tbatch\t", "\trun-batch\t", plain, fixed = TRUE), mf)
  s <- smk_run("--list", c("reference_levels: {run-batch: run2}", "group: run.batch"))
  expect(s$status != 0 && grepl("names column 'run-batch', and `group` names it 'run.batch', so diff and paired_diff would not use its reference level.", s$out, fixed = TRUE), paste("4: a reference level that would not be used:", s$out))
  expect(grepl("Give this column a name of letters, digits, . and _ in the mapping file, which begins with a letter and is not one of R's own words, such as repeat or function, and write this name in both keys.", s$out, fixed = TRUE), paste("4: the message must give the whole rule, which 6MWT breaks too:", s$out))
  # one mapping file has run-batch and the other run.batch: with both names in the key, both columns have their level
  writeLines(sub("\tbatch\t", "\trun.batch\t", plain, fixed = TRUE), file.path(wd, "data", "test2.txt"))
  s <- smk_run("--list", c("reference_levels: {run-batch: run2, run.batch: run2}", "group: run.batch", "mysample: [test, test2]"))
  expect(s$status == 0, paste("4: two mapping files with the two names of a column, both in the key:", s$out))
  s <- smk_run("--list", c("reference_levels: {run-batch: run2, run.batch: run1}", "group: run.batch", "mysample: [test, test2]"))   # diff would use run1 in the file with run-batch too
  expect(s$status != 0 && grepl("names column 'run-batch', and `group` names it 'run.batch', so diff and paired_diff would not use its reference level.", s$out, fixed = TRUE), paste("4: two names of a column with two levels:", s$out))
  s <- smk_run("--list", c("reference_levels: {run-batch: run2}", "group: [condition]"))
  expect(s$status == 0, paste("4: such a column in a formula only is right:", s$out))
  writeLines(paste0(sub("\tbatch\t", "\trun-batch\t", plain, fixed = TRUE), "\t", c("run.batch", rep(c("a", "b"), length.out = length(plain) - 1))), mf)
  s <- smk_run("--list", c("reference_levels: {run-batch: run2}", "group: run.batch"))
  expect(s$status == 0, paste("4: when the file has both columns, `group` names the other one:", s$out))
  writeLines(plain, mf)
  split <- readLines(file.path(root, "workflow", "rules", "make_tsv.smk"), encoding = "UTF-8")
  split <- split[seq(grep("^checkpoint makeBiomForDAtest:", split), length(split))]
  split <- split[seq_len(match(TRUE, grepl("^\\s*shell:", split)))]
  expect(any(grepl("^\\s+reference_levels=lambda w: reference_arg\\(\\[w\\.group\\]\\)", split)),
         "4: diff's split (makeBiomForDAtest) carries the key, so that a change of it makes the DA tables again")
  s <- smk_run("-n -p --cores 1 alpha_lmm paired_alpha", "reference_levels:")
  expect(s$status == 0 && all(grepl(" --reference_levels= > ", cmds("(alpha_lmm|alpha_div_subjectlevel_nonparam)\\.R"), fixed = TRUE)), "4: without the key the option is empty")
  for (x in c("null", "~")) {
    s <- smk_run(sprintf("-n -p --cores 1 alpha_lmm --config reference_levels=%s", shQuote(x)), "")
    expect(s$status == 0 && all(grepl(" --reference_levels= > ", cmds("alpha_lmm\\.R"), fixed = TRUE)), paste("4: --config reference_levels=", x, "unsets the key"))
  }
  s <- smk_run("--list --config reference_levels=condition:B", "")
  expect(s$status != 0 && grepl("(on the command line: --config 'reference_levels={condition: \"B\"}')", s$out, fixed = TRUE), "4: --config reference_levels=condition:B shows the command-line form")
  s <- smk_run("-n -p --cores 1 alpha_lmm --config 'reference_levels={condition: A}'", "")   # the test config has C
  expect(s$status == 0 && identical(arg(cmds("alpha_lmm\\.R")), "'condition=A&'"), "4: the command-line form works")
  # the DA rules: the tables (testDA, testDApair) carry the key; the effect sizes (EffSizePowerTest, EffSizePowerTestPaired) do not, so a
  # change of the key does not make them again (DAtest shuffles the labels before it spikes them: the order of the levels is noise there)
  rule_of <- function(file, name) {
    x <- readLines(file.path(root, "workflow", "rules", file), encoding = "UTF-8")
    i <- grep(sprintf("^(rule|checkpoint) %s:", name), x); j <- grep("^(rule|checkpoint) ", x); j <- c(j[j > i], length(x) + 1)[1]
    paste(x[i:(j - 1)], collapse = "\n")
  }
  for (r in list(c("DAtest.smk", "testDA"), c("DAtest_pair.smk", "testDApair")))
    expect(grepl("reference_levels=lambda w: reference_arg([w.group])", rule_of(r[1], r[2]), fixed = TRUE) &&
           grepl("--reference_levels={params.reference_levels:q} --reference_map=data/{wildcards.sample}.txt > {log:q}", rule_of(r[1], r[2]), fixed = TRUE),
           paste("4: rule", r[2], "passes the key of the group column and the full mapping file"))
  for (r in list(c("DAtest.smk", "EffSizePowerTest"), c("DAtest_pair.smk", "EffSizePowerTestPaired")))
    expect(!grepl("reference", rule_of(r[1], r[2])), paste("4: rule", r[2], "does not carry the key"))
} else skip("test_reference_levels.R part 4 (the rules)", "snakemake", "FALAPHYL_SNAKEMAKE")
