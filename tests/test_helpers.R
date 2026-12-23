# tests/helpers.R: where the tests find what they need, run_script() and skip_rest(). The scripts under test run with the
# test library: the folder in FALAPHYL_TEST_LIB, else the default folder when it exists, else none, and then R_LIBS is left
# as this process has it. run_script runs a script in a UTF-8 locale with this process's collation, and passes an argument
# with an en dash intact.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("expect")) source(file.path(root, "tests", "helpers.R"))
h <- new.env()   # a fresh copy of the helpers, whose test_lib can be changed here
ctype0 <- Sys.getlocale("LC_CTYPE")
invisible(Sys.setlocale("LC_CTYPE", "C"))   # as in a session without UTF-8, where the helpers look for a UTF-8 locale
tryCatch(sys.source(file.path(root, "tests", "helpers.R"), envir = h), finally = Sys.setlocale("LC_CTYPE", ctype0))
tmp <- tempfile("helpers"); dir.create(tmp)
no_dir <- file.path(tmp, "no_such_library")
sep <- .Platform$path.sep
with_env <- function(vars, expr) {   # expr with these environment variables (NA: not set), and the old values again after it
  old <- Sys.getenv(names(vars), unset = NA, names = TRUE)
  set <- function(v) for (n in names(v)) if (is.na(v[[n]])) Sys.unsetenv(n) else do.call(Sys.setenv, as.list(v[n]))
  on.exit(set(old)); set(vars)
  expr
}
err_of <- function(expr) tryCatch({ expr; "" }, error = conditionMessage)

# 1. Libraries and programs: the variable, else the default place or the PATH, else ""
home <- file.path(tmp, "home"); dir.create(file.path(home, "lib1"), recursive = TRUE)
prog <- file.path(tmp, "bin", "prog1"); dir.create(dirname(prog)); writeLines("#!/bin/sh", prog); Sys.chmod(prog, "755")
lib_with <- function(v, name = "lib1") with_env(c(FALAPHYL_X = v), h$find_lib("FALAPHYL_X", name, home))
prog_with <- function(v, name = "prog1") with_env(c(FALAPHYL_X = v, PATH = paste(dirname(prog), Sys.getenv("PATH"), sep = sep)), h$find_program("FALAPHYL_X", name))
expect(identical(lib_with(tmp), tmp), "a library: the variable must come before the default folder")
expect(identical(lib_with(NA), file.path(home, "lib1")) && identical(lib_with(""), file.path(home, "lib1")),
       "a library: the default folder must be used when the variable is not set or empty")
expect(identical(lib_with(NA, "lib2"), ""), "a library: without the variable and the default folder there must be none")
expect(identical(prog_with(NA), prog), "a program: the one on the PATH must be used when the variable is not set")
expect(identical(prog_with("/bin/sh"), "/bin/sh"), "a program: the variable must come before the PATH")
expect(identical(prog_with(NA, "no_such_program"), ""), "a program: without the variable and not on the PATH there must be none")
for (e in list(err_of(lib_with(no_dir)), err_of(prog_with(no_dir))))   # a mistyped path must not only skip tests
  expect(grepl("FALAPHYL_X", e, fixed = TRUE) && grepl(no_dir, e, fixed = TRUE), paste("a variable whose path does not exist must stop with both:", e))

# 2. The R_LIBS entry for system2(): none without a test library or a library to put first
r_libs <- function(lib, ...) { h$test_lib <- lib; with_env(c(R_LIBS = "/inherited"), h$r_libs_env(...)) }
expect(identical(r_libs(""), character()), "without a test library R_LIBS must not be set")
expect(identical(r_libs("", "/first"), paste0("R_LIBS=", shQuote(paste("/first", "/inherited", sep = sep)))),
       "without a test library, a library put first must be followed by the inherited R_LIBS")
expect(identical(r_libs("/test/lib"), paste0("R_LIBS=", shQuote("/test/lib"))), "R_LIBS must be the test library")
expect(identical(r_libs("/test/lib", "/first"), paste0("R_LIBS=", shQuote(paste("/first", "/test/lib", sep = sep)))),
       "a library put first must come before the test library")

# 3. run_script: R_LIBS, the locale and an en dash in an argument, seen from the script
child <- file.path(tmp, "child.R")
writeLines(c('a <- commandArgs(trailingOnly = TRUE)',
             'cat("R_LIBS=", Sys.getenv("R_LIBS"), "\\n", "UTF8=", l10n_info()[["UTF-8"]], "\\n",',
             '    "COLLATE=", Sys.getlocale("LC_COLLATE"), "\\n", sep = "")',
             'invisible(file.create(a[1]))'), child)
seen <- function(r, key) sub(paste0("^", key, "="), "", grep(paste0("^", key, "="), r$stdout, value = TRUE))
dash <- rawToChar(as.raw(c(0xe2, 0x80, 0x93)))   # an en dash, as the rules write it into file names
expect(nzchar(h$utf8_locale), "the tests need a UTF-8 locale (C.UTF-8 or en_US.UTF-8), and none is installed")
expect(!any(c("works", "l") %in% ls(h)), "the search for a UTF-8 locale must not leave its own variables behind")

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

# 4. skip_rest(): a SKIP line that names the variable, and the rest of the file is left out: a file run on its own ends
#    with status 0, and run_all.R goes on with the next file
td <- file.path(tmp, "repo", "tests"); dir.create(td, recursive = TRUE)
invisible(file.copy(file.path(root, "tests", c("helpers.R", "run_all.R")), td))
writeLines(c('if (!exists("run_script")) source("tests/helpers.R")', 'cat("before\\n")',
             'skip_rest("test_a.R part 2", "prog1", "FALAPHYL_X")', 'stop("after")'), file.path(td, "test_a.R"))
writeLines('expect(TRUE)', file.path(td, "test_b.R"))
run_in <- function(file) {
  old <- setwd(dirname(td)); on.exit(setwd(old))
  out <- suppressWarnings(system2("Rscript", c("--vanilla", file.path("tests", file)), stdout = TRUE, stderr = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), out = as.character(out))
}
line <- "SKIP test_a.R part 2: prog1 not found; set FALAPHYL_X"
r <- run_in("test_a.R")
expect(r$status == 0 && setequal(r$out, c("before", line)), paste("skip_rest() in a file run on its own:", r$status, paste(r$out, collapse = " | ")))
r <- run_in("run_all.R")
expect(r$status == 0 && setequal(trimws(r$out), c("before", line, "PASS test_a.R", "PASS test_b.R", "2 test files")),
       paste("skip_rest() under run_all.R:", r$status, paste(r$out, collapse = " | ")))

# 5. No test file holds a path of one person's computer (in two pieces here, or this file would hold them)
own <- paste0(c("/Us", "/private"), c("ers/", "/tmp"), collapse = "|")
for (f in list.files(file.path(root, "tests"), "\\.R$", recursive = TRUE)) {
  hit <- grep(own, readLines(file.path(root, "tests", f), warn = FALSE), useBytes = TRUE)
  expect(!length(hit), sprintf("tests/%s, line %s: a path of one computer; use find_lib() or find_program() (tests/helpers.R)", f, paste(hit, collapse = ", ")))
}

unlink(tmp, recursive = TRUE)
