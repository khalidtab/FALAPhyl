# SIAMCAT machine learning: a cross-validated classifier of case vs control samples (target "siamcat").
# Off unless config "siamcat: label_column" is set; with the block absent or label_column empty the target resolves to nothing.

SIAMCAT = {"label_column": "", "case": "", "control": "", "method": "lasso", "folds": 5, "resample": 3, "block_column": ""}
for _k, _v in config_block(config.get("siamcat"), "Config key siamcat", SIAMCAT).items():
    if isinstance(_v, list) and _k != "control":   # every other key takes one value, also when it is given as a list
        if len(_v) > 1:
            raise WorkflowError("Config key siamcat: %s takes one value, got a list of %d (%s)." % (_k, len(_v), ", ".join(map(str, _v))))
        _v = _v[0] if _v else None
    SIAMCAT[_k] = "" if _v is None else _v
SIAMCAT_LABELS = [str(SIAMCAT["label_column"]).strip()] if str(SIAMCAT["label_column"]).strip() else []
if SIAMCAT_LABELS:
    for _k in ("case", "control"):
        if any(isinstance(v, bool) for v in (SIAMCAT[_k] if isinstance(SIAMCAT[_k], list) else [SIAMCAT[_k]])):
            raise WorkflowError('Config key siamcat: %s was read as true/false; put levels such as "yes" and "no" in quotes.' % _k)
    if isinstance(SIAMCAT["control"], list):   # a YAML list works like the comma-separated string
        SIAMCAT["control"] = ",".join(str(v) for v in SIAMCAT["control"])
    if SIAMCAT["method"] not in ("lasso", "enet", "ridge", "randomForest"):
        raise WorkflowError("Config key siamcat: method is '%s'; use lasso, enet, ridge or randomForest." % SIAMCAT["method"])
    if not str(SIAMCAT["case"]).strip():
        raise WorkflowError("Config key siamcat: case is empty; name the level of '%s' treated as case." % SIAMCAT_LABELS[0])
    if not (isinstance(SIAMCAT["folds"], int) and SIAMCAT["folds"] >= 2 and isinstance(SIAMCAT["resample"], int) and SIAMCAT["resample"] >= 1):
        raise WorkflowError("Config keys siamcat: folds must be an integer of at least 2 and resample an integer of at least 1.")
    if "–" in SIAMCAT_LABELS[0] or "/" in SIAMCAT_LABELS[0]:
        raise WorkflowError("Config key siamcat: label_column '%s' must not contain '/' or an en dash (it is used in file names)." % SIAMCAT_LABELS[0])

rule siamcat_: # Train and cross-validate a SIAMCAT classifier (lasso, enet, ridge or randomForest); samples of a block stay in one fold
   conda:
      "../../workflow/envs/siamcat.yaml"
   wildcard_constraints:
      label="[^/–]+",
      method="lasso|enet|ridge|randomForest"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      performance=report("data/siamcat/{sample}/{label}–{method}_performance.tsv",
      caption="../report/siamcat.rst",
      category="Machine learning",
      subcategory="{label}",
      labels={
              "Description": "SIAMCAT cross-validated performance: AUROC with 95% CI, and AUPRC",
              "Data type": "Text file",
              "Label": "{label}",
              "Method": "{method}"}),
      features=report("data/siamcat/{sample}/{label}–{method}_features.tsv",
      caption="../report/siamcat.rst",
      category="Machine learning",
      subcategory="{label}",
      labels={
              "Description": "SIAMCAT feature weights",
              "Data type": "Text file",
              "Label": "{label}",
              "Method": "{method}"}),
      eval=report("data/plots/siamcat_{sample}/{label}–{method}_eval.svg",
      caption="../report/siamcat.rst",
      category="Machine learning",
      subcategory="{label}",
      labels={
              "Description": "SIAMCAT ROC and precision-recall curves",
              "Data type": "Plot - SVG",
              "Label": "{label}",
              "Method": "{method}"}),
      interpretation=report("data/plots/siamcat_{sample}/{label}–{method}_interpretation.svg",
      caption="../report/siamcat.rst",
      category="Machine learning",
      subcategory="{label}",
      labels={
              "Description": "SIAMCAT model interpretation plot",
              "Data type": "Plot - SVG",
              "Label": "{label}",
              "Method": "{method}"})
   params:
      case=SIAMCAT["case"],
      control=SIAMCAT["control"],
      folds=SIAMCAT["folds"],
      resample=SIAMCAT["resample"],
      block=SIAMCAT["block_column"],
      color=config["color"][0],
      width=config["width"][0],
      height=config["height"][0]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/siamcat–{sample}–{label}–{method}.txt"
   message: "Machine learning: SIAMCAT {wildcards.method} classifier of {wildcards.label} in {wildcards.sample}"
   shell: # --opt={value:q}: Snakemake leaves an empty value unquoted, which would drop the argument after a short flag
      "Rscript --vanilla ./workflow/scripts/siamcat.R -i {input.tsv:q} -m {input.map:q} -l {wildcards.label:q} --case={params.case:q} --control={params.control:q} -t {wildcards.method} -k {params.folds} -r {params.resample} --block={params.block:q} --color={params.color:q} -o {output.performance:q} -f {output.features:q} -e {output.eval:q} -p {output.interpretation:q} -x {params.width} -y {params.height} > {log:q} 2>&1"

rule siamcat:
   input:
      expand(["data/siamcat/{sample}/{label}–{method}_performance.tsv", "data/siamcat/{sample}/{label}–{method}_features.tsv",
              "data/plots/siamcat_{sample}/{label}–{method}_eval.svg", "data/plots/siamcat_{sample}/{label}–{method}_interpretation.svg"],
             sample=config["mysample"], label=SIAMCAT_LABELS, method=[SIAMCAT["method"]])
