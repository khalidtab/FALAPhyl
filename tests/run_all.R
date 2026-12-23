# Sources every tests/test_*.R, prints PASS/FAIL per file, exits 1 on any failure.
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)])))
source(file.path(here, "helpers.R"))
files <- sort(list.files(here, pattern = "^test_.*\\.R$", full.names = TRUE))
failed <- 0
for (f in files) {
  res <- tryCatch({ source(f, local = new.env()); NULL }, skip_rest = function(e) NULL,   # skip_rest(): helpers.R
                  error = function(e) conditionMessage(e))
  if (is.null(res)) cat("PASS", basename(f), "\n") else { failed <- failed + 1; cat("FAIL", basename(f), "-", res, "\n") }
}
cat(length(files), "test files\n")
if (failed > 0) quit(status = 1)
