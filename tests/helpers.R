# Shared helpers for tests/test_*.R
test_lib <- Sys.getenv("FALAPHYL_TEST_LIB", "/private/tmp/claude-501/s/430263002609/scratchpad/Rlib")

# Run an Rscript with --vanilla and R_LIBS set to the test library.
# Returns list(status, stdout, stderr).
run_script <- function(script, args = character()) {
  out <- tempfile(); err <- tempfile()
  on.exit(unlink(c(out, err)))
  status <- system2("Rscript", c("--vanilla", shQuote(script), args), stdout = out, stderr = err,
                    env = paste0("R_LIBS=", shQuote(test_lib)))
  list(status = status, stdout = readLines(out, warn = FALSE), stderr = readLines(err, warn = FALSE))
}

expect <- function(cond, msg = "expectation failed") {
  if (!isTRUE(cond)) stop(msg, call. = FALSE)
  invisible(TRUE)
}
