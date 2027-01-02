# Mixed-model alpha diversity: one linear mixed model (lmerTest::lmer, random intercept) per alpha metric in `alpha` and
# model in `alpha_models`, or a linear model (lm) when the model's random effect is empty.
# Off unless config "alpha_models" lists models; with the block absent or empty the target alpha_lmm resolves to nothing.

import re

ALPHA_MODELS = {}
for _alpha_i, _alpha_m in enumerate(config_list(config.get("alpha_models") or []), 1):
    _alpha_name = str(_alpha_m.get("name") or "") if isinstance(_alpha_m, dict) else ""
    _alpha_m = config_block(_alpha_m, "Config key alpha_models: model %s" % ("'%s'" % _alpha_name if _alpha_name else _alpha_i),
                            ("name", "formula", "random"), {"random_effect": "random"})   # clinical_association calls it random_effect
    if not _alpha_name:
        raise WorkflowError("Config key alpha_models: every model needs a name.")
    # The name becomes part of the output and log file names and of the shell command line
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", _alpha_name):
        raise WorkflowError("Config key alpha_models: model name '%s' may only contain the letters A-Z and a-z, digits, '_', '.' and '-', "
                            "and must start with a letter, a digit or '_' (it becomes part of file names)." % _alpha_name)
    if _alpha_name in ALPHA_MODELS:
        raise WorkflowError("Config key alpha_models: the model name '%s' is used twice." % _alpha_name)
    if _alpha_m.get("formula") is None or not str(_alpha_m.get("formula")).strip():
        raise WorkflowError("Config key alpha_models: model '%s' has no formula." % _alpha_name)
    _alpha_m["formula"] = formula_check(_alpha_m["formula"], "Config key alpha_models: model '%s'" % _alpha_name, "alpha")   # formula_scan.py
    if not isinstance(_alpha_m.get("random") or "", str):
        raise WorkflowError("Config key alpha_models: model '%s' needs one column name (or \"\") as random." % _alpha_name)
    ALPHA_MODELS[_alpha_name] = _alpha_m

rule alpha_lmm_: # Type III ANOVA, coefficients with 95% CI, Tukey contrasts, variance components and residual normality for one metric and model
   conda:
      "../../workflow/envs/lmm.yaml"
   wildcard_constraints:
      alpha="[^/–]+",
      model="[^/–]+"
   input:
      alpha="data/alpha_div/calc_{sample}–{alpha}.txt",
      counts="data/tsv/{sample}.tsv",   # shows the samples without reads, which are left out
      map="data/{sample}.txt"
   output:
      report("data/alpha_div/models/{sample}/{alpha}–{model}.txt",
      caption="../report/alpha_lmm.rst",
      category="Alpha diversity",
      subcategory="{alpha}",
      labels={
              "Description": "Mixed model of alpha diversity",
              "Data type": "Text file",
              "Method": "{alpha}",
              "Model": "{model}"})
   params:
      formula=lambda w: ALPHA_MODELS[w.model]["formula"],
      random=lambda w: ALPHA_MODELS[w.model].get("random") or "",
      reference_levels=lambda w: reference_arg(formulas=[ALPHA_MODELS[w.model]["formula"]]),   # reference_levels.py
      subjects=lambda w: subjects_as_text(w.sample, [ALPHA_MODELS[w.model].get("random")], [ALPHA_MODELS[w.model]["formula"]])   # mapping_file.py
   log:
      "data/logs/alpha_lmm–{sample}–{alpha}–{model}.txt"
   message: "Alpha diversity - {wildcards.alpha}: Fitting the model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/alpha_lmm.R -i {input.alpha:q} --counts={input.counts:q} -m {input.map:q} --formula={params.formula:q} --random={params.random:q} -n {wildcards.model:q} -o {output:q} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

rule alpha_lmm:
   input:
      expand("data/alpha_div/models/{sample}/{alpha}–{model}.txt", sample=config["mysample"], alpha=config["alpha"], model=list(ALPHA_MODELS))
