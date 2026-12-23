# Shared helpers for tests/test_*.R

# Where the tests find what they need (README.md, section Running the tests). A variable whose path does not exist stops.
# An R library: the folder in the variable `var`, else ~/.local/share/falaphyl/<name> when that folder exists, else "".
find_lib <- function(var, name, home = "~/.local/share/falaphyl") {
  set <- Sys.getenv(var); default <- path.expand(file.path(home, name))
  if (nzchar(set) && !dir.exists(set)) stop(var, " is set to '", set, "', which is not a folder", call. = FALSE)
  if (nzchar(set)) set else if (dir.exists(default)) default else ""
}
# A program: the one in the variable `var`, else `name` on the PATH, else ""
find_program <- function(var, name) {
  set <- Sys.getenv(var); found <- unname(Sys.which(if (nzchar(set)) set else name))
  if (nzchar(set) && !nzchar(found)) stop(var, " is set to '", set, "', which is not a program", call. = FALSE)
  found
}
# The line of a test that leaves something out because `needs` is not on this computer
skip <- function(what, needs, var) message("SKIP ", what, ": ", needs, " not found; set ", var)
# The same for the rest of a test file: run_all.R goes on with the next file, and a file run on its own ends with status 0
skip_rest <- function(what, needs, var) {
  skip(what, needs, var)
  rest <- structure(list(message = "the rest of this test file was left out", call = NULL), class = c("skip_rest", "condition"))
  signalCondition(rest)   # run_all.R catches it
  if (interactive()) stop(rest) else quit(status = 0)
}

# The R library the scripts under test run with; "" is none: R_LIBS is then left as it is, so the scripts use the
# libraries of the R that runs them.
test_lib <- find_lib("FALAPHYL_TEST_LIB", "test-rlib")

# The env entry for system2() that sets R_LIBS: the libraries in `first`, then the test library. Without a test library,
# `first` is followed by the R_LIBS this process has, and with nothing in `first` R_LIBS is not set at all.
r_libs_env <- function(first = character()) {
  first <- first[nzchar(first)]
  if (!length(first) && !nzchar(test_lib)) return(character())
  libs <- c(first, if (nzchar(test_lib)) test_lib else Sys.getenv("R_LIBS"))
  paste0("R_LIBS=", shQuote(paste(libs[nzchar(libs)], collapse = .Platform$path.sep)))
}

# A UTF-8 locale for the scripts, as the pipeline has: in the C locale, readr cannot open the effectSize–<N>–<code>
# folders and system2() cannot pass an argument with an en dash. "" when the system has none.
utf8_locale <- if (isTRUE(l10n_info()[["UTF-8"]])) Sys.getlocale("LC_CTYPE") else local({
  works <- function(l) {
    old <- Sys.getlocale("LC_CTYPE")
    on.exit(Sys.setlocale("LC_CTYPE", old))
    nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", l)))
  }
  l <- Find(works, c("C.UTF-8", "en_US.UTF-8", "C.utf8", "en_US.utf8"))
  if (is.null(l)) "" else l
})

# Run an Rscript with --vanilla, R_LIBS from r_libs_env(first_libs), and the UTF-8 locale for its characters (LC_CTYPE;
# the collation stays this process's, so sorting does not change). This process switches its LC_CTYPE to that locale
# too while launching, so that an argument with an en dash is passed intact.
# Returns list(status, stdout, stderr).
run_script <- function(script, args = character(), first_libs = character()) {
  locale <- character()
  if (nzchar(utf8_locale)) {
    old <- Sys.getlocale("LC_CTYPE")
    on.exit(Sys.setlocale("LC_CTYPE", old), add = TRUE)
    locale <- c("LC_ALL=", paste0("LC_CTYPE=", utf8_locale), paste0("LC_COLLATE=", Sys.getlocale("LC_COLLATE")))
    Sys.setlocale("LC_CTYPE", utf8_locale)
  }
  out <- tempfile(); err <- tempfile()
  on.exit(unlink(c(out, err)), add = TRUE)
  status <- system2("Rscript", c("--vanilla", shQuote(script), args), stdout = out, stderr = err,
                    env = c(r_libs_env(first_libs), locale))
  list(status = status, stdout = readLines(out, warn = FALSE), stderr = readLines(err, warn = FALSE))
}

expect <- function(cond, msg = "expectation failed") {
  if (!isTRUE(cond)) stop(msg, call. = FALSE)
  invisible(TRUE)
}
