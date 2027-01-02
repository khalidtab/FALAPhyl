# Taxon association with clinical variables (MaAsLin 3), one run per variable listed under config "clinical_association".
# Off unless "variables" lists at least one mapping column; with the block absent or the list empty the target
# "clinical" resolves to nothing.

# The settings of the block and their defaults. Any other key in the block stops the run (config_checks.py).
CLINICAL = {"variables": [], "covariates": [], "formula": "", "random_effect": "", "min_prevalence": 0.1}
CLINICAL.update(config_block(config.get("clinical_association") or None, "Config key clinical_association", CLINICAL,
                             {"random": "random_effect"}))   # alpha_models calls it random

def _clinical_columns(key):
    cols = config_list(CLINICAL.get(key) or [])
    if any(isinstance(c, (dict, list)) for c in cols):
        raise WorkflowError("Config key clinical_association: %s must be a list of mapping-file columns." % key)
    return [str(c) for c in cols]

CLINICAL_VARS = list(dict.fromkeys(_clinical_columns("variables")))
CLINICAL_COVS = _clinical_columns("covariates")
for _v in CLINICAL_VARS:
    if "/" in _v:
        raise WorkflowError("Config key clinical_association: variable '%s' must not contain '/' (it names the output files)." % _v)
for _c in CLINICAL_COVS:
    if "," in _c:
        raise WorkflowError("Config key clinical_association: covariate '%s' must not contain a comma." % _c)
# formula: the covariates as a model formula (formula_scan.py); the legacy keys covariates and random_effect are that
# formula too, so only one of the two styles may be set
CLINICAL_FORMULA = formula_text(CLINICAL.get("formula"), "Config key clinical_association")
if CLINICAL_FORMULA and (CLINICAL_COVS or str(CLINICAL.get("random_effect") or "").strip()):
    raise WorkflowError('Config key clinical_association: set either formula, or covariates and random_effect, not both; e.g. formula: "age + smoking + (1 | subject_ID)".')
if CLINICAL_FORMULA:
    CLINICAL_FORMULA = formula_check(CLINICAL_FORMULA, "Config key clinical_association", "clinical")

# In versions from before 1 January 2027, and in the first one of that day, rows of the variable could be wrong next to other terms of the model (README). Snakemake does not see a change inside a script: this param makes
# the finished tables of such models again. The table of a variable alone cannot have such rows, and it stays.
CLINICAL_CORRECTED = {"corrected": "rows next to other terms"} if CLINICAL_COVS or CLINICAL_FORMULA or str(CLINICAL.get("random_effect") or "").strip() else {}

rule clinical_association: # MaAsLin 3 (TSS, LOG) of one clinical variable, adjusted for the terms of the formula (or the covariates and random intercept)
   conda:
      "../../workflow/envs/maaslin3.yaml"
   wildcard_constraints:
      sample="[^/]+",
      variable="[^/]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      tsv=report("data/clinical/{sample}/{variable}_associations.tsv",
      category="Clinical association",
      subcategory="{variable}",
      labels={
              "Description": "MaAsLin 3 associations (abundance and prevalence models)",
              "Data type": "Text file",
              "Variable": "{variable}"}),
      svg=report("data/plots/clinical_{sample}/{variable}_top.svg",
      category="Clinical association",
      subcategory="{variable}",
      labels={
              "Description": "Coefficients of the features with q < 0.25",
              "Data type": "Plot - SVG",
              "Variable": "{variable}"})
   params:
      covariates=lambda w: ",".join(c for c in CLINICAL_COVS if c != w.variable),
      formula=CLINICAL_FORMULA,
      random_effect=str(CLINICAL.get("random_effect") or ""),
      min_prevalence=CLINICAL.get("min_prevalence"),
      width=config["width"][0],
      height=config["height"][0],
      reference_levels=lambda w: reference_arg([w.variable] + list(CLINICAL_COVS), [CLINICAL_FORMULA]),   # reference_levels.py
      subjects=lambda w: subjects_as_text(w.sample, [CLINICAL.get("random_effect")], [CLINICAL_FORMULA]),   # mapping_file.py
      **CLINICAL_CORRECTED
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/clinical–{sample}–{variable}.txt"
   message: "Clinical association: MaAsLin 3 for {wildcards.variable} in {wildcards.sample}"
   # formula, covariates and random_effect are often empty, and Snakemake's :q leaves an empty value unquoted, so "-c "
   # would swallow the next flag. The --option=value form keeps an empty value attached to its option.
   shell:
      "Rscript --vanilla ./workflow/scripts/clinical_association.R -i {input.tsv:q} -m {input.map:q} -v {wildcards.variable:q} --formula={params.formula:q} --covariates={params.covariates:q} --random_effect={params.random_effect:q} -p {params.min_prevalence:q} -o {output.tsv:q} -s {output.svg:q} -x {params.width} -y {params.height} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

rule clinical:
   input:
      expand("data/clinical/{sample}/{variable}_associations.tsv", sample=config["mysample"], variable=CLINICAL_VARS),
      expand("data/plots/clinical_{sample}/{variable}_top.svg", sample=config["mysample"], variable=CLINICAL_VARS)
