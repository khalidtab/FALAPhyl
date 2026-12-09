# Taxon association with clinical variables (MaAsLin 3), one run per variable listed under config "clinical_association".
# Off unless "variables" lists at least one mapping column; with the block absent or the list empty the target
# "clinical" resolves to nothing.

CLINICAL = {"variables": [], "covariates": [], "random_effect": "", "min_prevalence": 0.1}
if not isinstance(config.get("clinical_association") or {}, dict):
    raise WorkflowError("Config key clinical_association must be a block with variables, covariates, random_effect and min_prevalence.")
CLINICAL.update(config.get("clinical_association") or {})

def _clinical_columns(key):
    cols = CLINICAL.get(key) or []
    if isinstance(cols, str):
        cols = [cols]
    if not isinstance(cols, list):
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

rule clinical_association: # MaAsLin 3 (TSS, LOG) of one clinical variable, adjusted for the covariates, with an optional random intercept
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
      random_effect=str(CLINICAL.get("random_effect") or ""),
      min_prevalence=CLINICAL.get("min_prevalence"),
      width=config["width"][0],
      height=config["height"][0]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/clinical–{sample}–{variable}.txt"
   message: "Clinical association: MaAsLin 3 for {wildcards.variable} in {wildcards.sample}"
   # covariates and random_effect are often empty, and Snakemake's :q leaves an empty value unquoted, so "-c " would
   # swallow the next flag. The --option=value form keeps an empty value attached to its option.
   shell:
      "Rscript --vanilla ./workflow/scripts/clinical_association.R -i {input.tsv:q} -m {input.map:q} -v {wildcards.variable:q} --covariates={params.covariates:q} --random_effect={params.random_effect:q} -p {params.min_prevalence:q} -o {output.tsv:q} -s {output.svg:q} -x {params.width} -y {params.height} > {log:q} 2>&1"

rule clinical:
   input:
      expand("data/clinical/{sample}/{variable}_associations.tsv", sample=config["mysample"], variable=CLINICAL_VARS),
      expand("data/plots/clinical_{sample}/{variable}_top.svg", sample=config["mysample"], variable=CLINICAL_VARS)
