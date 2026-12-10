# Task 11: tests/helpers.R. The scripts under test run with the test library: FALAPHYL_TEST_LIB, else the scratch
# library when that folder exists, else none, and then R_LIBS is left as this process has it. run_script runs a
# script in a UTF-8 locale with this process's collation, and passes an argument with an en dash intact.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("expect")) source(file.path(root, "tests", "helpers.R"))
h <- new.env()   # a fresh copy of the helpers, whose test_lib can be changed here
sys.source(file.path(root, "tests", "helpers.R"), envir = h)
tmp <- tempfile("helpers"); dir.create(tmp)
no_dir <- file.path(tmp, "no_such_library")
sep <- .Platform$path.sep

# 1. Which test library
expect(identical(h$find_test_lib("/x/override", no_dir), "/x/override"), "FALAPHYL_TEST_LIB must override the default")
expect(identical(h$find_test_lib("", tmp), tmp), "the default library must be used when FALAPHYL_TEST_LIB is unset")
expect(identical(h$find_test_lib("", no_dir), ""),
       "with FALAPHYL_TEST_LIB unset and no default folder there must be no test library")

# 2. The R_LIBS entry for system2(): none without a test library or a library to put first
old_libs <- Sys.getenv("R_LIBS", unset = NA)
Sys.setenv(R_LIBS = "/inherited")
h$test_lib <- ""
expect(identical(h$r_libs_env(), character()), "without a test library R_LIBS must not be set")
expect(identical(h$r_libs_env("/first"), paste0("R_LIBS=", shQuote(paste("/first", "/inherited", sep = sep)))),
       "without a test library, a library put first must be followed by the inherited R_LIBS")
h$test_lib <- "/test/lib"
expect(identical(h$r_libs_env(), paste0("R_LIBS=", shQuote("/test/lib"))), "R_LIBS must be the test library")
expect(identical(h$r_libs_env("/first"), paste0("R_LIBS=", shQuote(paste("/first", "/test/lib", sep = sep)))),
       "a library put first must come before the test library")
if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs)

# 3. run_script: R_LIBS, the locale and an en dash in an argument, seen from the script
child <- file.path(tmp, "child.R")
writeLines(c('a <- commandArgs(trailingOnly = TRUE)',
             'cat("R_LIBS=", Sys.getenv("R_LIBS"), "\\n", "UTF8=", l10n_info()[["UTF-8"]], "\\n",',
             '    "COLLATE=", Sys.getlocale("LC_COLLATE"), "\\n", sep = "")',
             'invisible(file.create(a[1]))'), child)
seen <- function(r, key) sub(paste0("^", key, "="), "", grep(paste0("^", key, "="), r$stdout, value = TRUE))
dash <- rawToChar(as.raw(c(0xe2, 0x80, 0x93)))   # an en dash, as the rules write it into file names
expect(nzchar(h$utf8_locale), "the tests need a UTF-8 locale (C.UTF-8 or en_US.UTF-8), and none is installed")

ctype0 <- Sys.getlocale("LC_CTYPE")
h$test_lib <- ""
f1 <- file.path(tmp, paste0("no", dash, "lib.txt"))
r <- h$run_script(child, shQuote(f1))
expect(r$status == 0, paste("run_script failed:", paste(r$stderr, collapse = " ")))
expect(identical(seen(r, "R_LIBS"), Sys.getenv("R_LIBS")), "without a test library the script must keep the inherited R_LIBS")
expect(identical(seen(r, "UTF8"), "TRUE"), "run_script must run the script in a UTF-8 locale")
expect(identical(seen(r, "COLLATE"), Sys.getlocale("LC_COLLATE")), "run_script must keep this process's collation")
expect(file.exists(f1), "an argument with an en dash must reach the script intact")
h$test_lib <- tmp
f2 <- file.path(tmp, paste0("with", dash, "lib.txt"))
r <- h$run_script(child, shQuote(f2), first_libs = no_dir)
expect(r$status == 0 && identical(seen(r, "R_LIBS"), paste(no_dir, tmp, sep = sep)),
       paste("R_LIBS should be the library put first, then the test library; got", seen(r, "R_LIBS")))
expect(file.exists(f2), "an argument with an en dash must reach the script intact (with a test library)")
expect(identical(Sys.getlocale("LC_CTYPE"), ctype0), "run_script must restore this process's LC_CTYPE")

unlink(tmp, recursive = TRUE)
