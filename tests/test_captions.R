# workflow/report/*.rst: the captions of the Snakemake report. Snakemake fills in the names (jinja2) and turns the text into
# HTML (docutils). A mistake in the markup does not stop it: the report then shows an error box inside the caption. For
# example, g__ is a link when it is not in double backticks. This test makes every caption the same way and wants no message.
root <- if (exists("here")) dirname(here) else normalizePath(".")
if (!exists("expect")) source(file.path(root, "tests", "helpers.R"))
smk <- find_program("FALAPHYL_SNAKEMAKE", "snakemake")
if (!nzchar(smk)) skip_rest("test_captions.R (all of it)", "snakemake", "FALAPHYL_SNAKEMAKE")
python <- file.path(dirname(normalizePath(smk)), "python")   # jinja2 and docutils are installed with Snakemake
if (!file.exists(python)) skip_rest("test_captions.R (all of it)", "the python next to the program snakemake", "FALAPHYL_SNAKEMAKE")

code <- tempfile(fileext = ".py")
writeLines(c(
  'import glob, io, os, sys',
  'from docutils.core import publish_parts',
  'from jinja2 import Environment',
  'class Anything:   # snakemake.wildcards.sample, snakemake.params.method and so on',
  '    def __getattr__(self, name): return self',
  '    def __str__(self): return "sample_1"',
  'for path in sorted(glob.glob(os.path.join(sys.argv[1], "*.rst"))):',
  '    messages = io.StringIO()',
  '    with open(path, encoding="utf-8") as file:',
  '        text = Environment().from_string(file.read()).render(snakemake=Anything())',
  '    publish_parts(text, writer_name="html", settings_overrides={"warning_stream": messages})',
  '    print(os.path.basename(path), " ".join(messages.getvalue().split()), sep="\\t")'), code)
out <- system2(python, c("-I", shQuote(code), shQuote(file.path(root, "workflow", "report"))), stdout = TRUE, stderr = TRUE)
expect(is.null(attr(out, "status")), paste("the captions could not be made:", paste(tail(out, 5), collapse = " | ")))
captions <- list.files(file.path(root, "workflow", "report"), pattern = "\\.rst$")
expect(length(out) == length(captions) && length(captions) > 20, "every caption must be made")
bad <- grep("\t.", out, value = TRUE)
expect(!length(bad), paste("captions with an error:", paste(sub("\t", ": ", bad), collapse = " | ")))
unlink(code)
