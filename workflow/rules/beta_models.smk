# Multi-variable PERMANOVA (vegan::adonis2) and optional constrained ordination (dbRDA / RDA / CCA).
# Everything here is off unless config "beta_models" (a list of models) and "constrained_ordination" (flags) are set;
# with either key absent or empty the targets below resolve to nothing.
import re
import shlex

def _permutations(m):
    """A model's permutations: absent or null = 999; a quoted whole number ("999") counts as that number"""
    p = m.get("permutations")
    if p is None:
        return 999
    return int(p) if isinstance(p, str) and re.fullmatch("[0-9]+", p.strip()) else p

def _blocks_setting(value, key):
    """The permutation blocks that config key `key` asks for: None when it is not set (absent, null, "" or []), so the
    next setting applies; "" for free permutations ("none" or "false" in any case, or YAML false); otherwise the mapping
    column. A one-item list counts as its item (the list style of the older keys)."""
    if isinstance(value, list):
        if len(value) > 1:
            raise WorkflowError("Config key %s: give one mapping column for the permutation blocks, not %s." % (key, value))
        value = value[0] if value else None
    if value is None:
        return None
    if isinstance(value, bool):
        if value:
            raise WorkflowError("Config key %s: true is not a mapping column; give the column of subjects (e.g. subject_ID), or none for free permutations." % key)
        return ""
    if isinstance(value, (dict, list)):
        raise WorkflowError("Config key %s: give one mapping column for the permutation blocks, not %s." % (key, value))
    text = str(value).strip()
    if not text:
        return None
    if text.lower() in ("none", "false"):
        return ""
    if text.lower() == "true":
        raise WorkflowError("Config key %s: true is not a mapping column; give the column of subjects (e.g. subject_ID), or none for free permutations." % key)
    return text

BETA_MODELS = {}
for _i, _m in enumerate(config_list(config.get("beta_models") or []), 1):
    _name = _m.get("name") if isinstance(_m, dict) else None
    _name = "" if _name is None or isinstance(_name, (dict, list)) else str(_name)   # YAML may read a name as a number
    _m = config_block(_m, "Config key beta_models: model %s" % ("'%s'" % _name if _name else _i), ("name", "formula", "by", "blocks", "permutations"))
    if not _name.strip():
        raise WorkflowError("Config key beta_models: every model needs a name.")
    if _name in BETA_MODELS:
        raise WorkflowError("Config key beta_models: every model needs a unique name.")
    BETA_MODELS[_name] = _m
for _name, _m in BETA_MODELS.items():
    for _key in ("formula",):
        if _m.get(_key) is None or _m.get(_key) == "":
            raise WorkflowError("Config key beta_models: model '%s' has no %s." % (_name, _key))
    if _m.get("by", "margin") not in ("terms", "margin", "onedf", "none"):
        raise WorkflowError("Config key beta_models: model '%s' has by='%s'; use terms, margin, onedf or none." % (_name, _m.get("by")))
    if "–" in _name or "/" in _name:
        raise WorkflowError("Config key beta_models: model name '%s' must not contain '/' or an en dash." % _name)
    _m["formula"] = formula_check(_m["formula"], "Config key beta_models: model '%s'" % _name, "beta")   # formula_scan.py: one line, or stop
    if not _m["formula"]:                                    # spaces or line breaks only
        raise WorkflowError("Config key beta_models: model '%s' has no formula." % _name)
    _perms = _permutations(_m)   # vegan 2.7-5 cannot test with fewer than 2
    if isinstance(_perms, bool) or not isinstance(_perms, int) or _perms < 2:
        raise WorkflowError("Config key beta_models: model '%s' has permutations: %s; use a whole number of at least 2 (999 by default)." % (_name, _perms))
    _blocks_setting(_m.get("blocks"), "beta_models (model '%s'): blocks" % _name)   # stops on several columns or true

def _model(wildcards):
    return BETA_MODELS[wildcards.model]

# Permutation blocks of a model (a mapping column of subjects, e.g. subject_ID for repeated measures): its own blocks;
# when that is absent, null or "", the top-level beta_blocks; when neither is set, free permutations. Read when the job is
# built, so a malformed beta_blocks stops only these jobs. The column is shell-quoted in params, not with {x:q}: Snakemake 7
# renders an empty {x:q} as nothing, which left -k without its argument.
def _blocks(wildcards):
    """(column, where it came from): ("", ...) = free permutations; where = beta_models, beta_blocks or unset"""
    own = _blocks_setting(_model(wildcards).get("blocks"), "beta_models (model '%s'): blocks" % wildcards.model)
    if own is not None:
        return own, "beta_models"
    top = _blocks_setting(config.get("beta_blocks"), "beta_blocks")
    return ("", "unset") if top is None else (top, "beta_blocks")

def _subject_hint(wildcards):
    """config subjectID, shell-quoted, for a model with no blocks set at all: with free permutations the scripts warn
    when that column shows repeated subjects and the model has subject-level terms. '' otherwise, so a change of
    subjectID reruns only the jobs whose output it changes."""
    if _blocks(wildcards)[1] != "unset":
        return "''"
    s = config.get("subjectID")
    s = (s[0] if s else None) if isinstance(s, list) else s
    return shlex.quote("" if s is None else str(s).strip())

def _subjects(wildcards):
    """The param `subjects` of a model (mapping_file.py): its groups are its blocks, those in its formula and, for the warning of _subject_hint(), the subjects of a model with no blocks set"""
    blocks, where = _blocks(wildcards)
    return subjects_as_text(wildcards.sample, [blocks] + (config_list(config.get("subjectID"))[:1] if where == "unset" else []), [_model(wildcards)["formula"]])

# Ordination (method, dist) pairs; "dist" is the input kind for rda (CLR / PhILR_coords) and cca (counts)
_ord = config_block(config.get("constrained_ordination") or None, "Config key constrained_ordination", ("dbrda", "rda", "cca"))
_ord = {k: config_flag(v, "Config key constrained_ordination: %s" % k) for k, v in _ord.items()}
ORDINATIONS = []
if _ord.get("dbrda"):
    ORDINATIONS += [("dbrda", d) for d in config["distances"]]
if _ord.get("rda"):
    ORDINATIONS += [("rda", "CLR")] + ([("rda", "PhILR_coords")] if "PhILR" in config["distances"] else [])
if _ord.get("cca"):
    ORDINATIONS += [("cca", "counts")]

# beta_div would otherwise also match PhILR_coords as a distance name
ruleorder: philr_coords > beta_div

rule philr_coords: # PhILR balances (samples as rows), the input of rda on PhILR
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   input:
      "data/tsv/{sample}.tsv"
   output:
      "data/distance/beta_div/{sample}–PhILR_coords.tsv"
   params:
      samples=lambda w: mapping_key(w.sample, [])   # see filter_biom
   log:
      "data/logs/PhILR_coords–{sample}.txt"
   message: "Beta diversity: Calculating the PhILR coordinates for {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/beta_diversity.R -i {input} -d PhILR -c {output} > {log} 2>&1"

rule adonis2_model: # PERMANOVA with several variables in one model (adonis2); optionally restricted permutations within blocks
   conda:
      "../../workflow/envs/vegan.yaml"
   wildcard_constraints:
      dist="[^/–]+",
      model="[^/–]+"
   input:
      dist="data/distance/beta_div/{sample}–{dist}.tsv",
      counts="data/tsv/{sample}.tsv",   # shows the samples without reads, which are left out
      map="data/{sample}.txt"
   output:
      report("data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt",
      caption="../report/beta_models.rst",
      category="Beta diversity",
      subcategory="{dist}",
      labels={
              "Description": "ADONIS2 multi-variable model",
              "Data type": "Text file",
              "Distance type": "{dist}",
              "Model": "{model}"})
   params:
      formula=lambda w: _model(w)["formula"],
      by=lambda w: _model(w).get("by", "margin"),
      blocks=lambda w: shlex.quote(_blocks(w)[0]),
      blocks_key=lambda w: _blocks(w)[1],
      subject=_subject_hint,
      perms=lambda w: _permutations(_model(w)),
      reference_levels=lambda w: reference_arg(formulas=[_model(w)["formula"]]),   # reference_levels.py
      subjects=_subjects
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ADONIS2–{sample}–{dist}–{model}.txt"
   message: "Beta diversity - {wildcards.dist}: Calculating the adonis2 model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/beta_models.R -i {input.dist:q} --counts={input.counts:q} -o {output:q} -m {input.map:q} --formula={params.formula:q} -b {params.by} -k {params.blocks} -K {params.blocks_key} -u {params.subject} -p {params.perms} -n {wildcards.model:q} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

def _ordination_input(wildcards):
    if wildcards.method == "dbrda":
        return "data/distance/beta_div/%s–%s.tsv" % (wildcards.sample, wildcards.dist)
    if wildcards.dist == "PhILR_coords":
        return "data/distance/beta_div/%s–PhILR_coords.tsv" % wildcards.sample
    return "data/tsv/%s.tsv" % wildcards.sample

rule constrained_ordination_: # dbRDA on a distance matrix, RDA on CLR counts or PhILR coordinates, CCA on counts, each constrained by a beta_models formula
   conda:
      "../../workflow/envs/vegan.yaml"
   wildcard_constraints:
      method="dbrda|rda|cca",
      dist="[^/–]+",
      model="[^/–]+"
   input:
      table=_ordination_input,
      counts="data/tsv/{sample}.tsv",   # shows the samples without reads, which are left out
      map="data/{sample}.txt"
   output:
      txt=report("data/distance/ORDINATION/{sample}/{method}–{dist}–{model}.txt",
      caption="../report/beta_models.rst",
      category="Beta diversity",
      subcategory="{dist}",
      labels={
              "Description": "Constrained ordination ({method}): anova by terms, margin and axis, adjusted R2",
              "Data type": "Text file",
              "Distance type": "{dist}",
              "Model": "{model}"}),
      svg=report("data/plots/ordination_{sample}/{method}–{dist}–{model}.svg",
      caption="../report/beta_models.rst",
      category="Beta diversity",
      subcategory="{dist}",
      labels={
              "Description": "Constrained ordination ({method}) triplot",
              "Data type": "Plot - SVG",
              "Distance type": "{dist}",
              "Model": "{model}"})
   params:
      formula=lambda w: _model(w)["formula"],
      blocks=lambda w: shlex.quote(_blocks(w)[0]),
      blocks_key=lambda w: _blocks(w)[1],
      subject=_subject_hint,
      perms=lambda w: _permutations(_model(w)),
      width=config["width"][0],
      height=config["height"][0],
      reference_levels=lambda w: reference_arg(formulas=[_model(w)["formula"]]),   # reference_levels.py
      subjects=_subjects
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ORDINATION–{sample}–{method}–{dist}–{model}.txt"
   message: "Beta diversity - {wildcards.dist}: Constrained ordination ({wildcards.method}) for model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/constrained_ordination.R -t {wildcards.method} -i {input.table:q} --counts={input.counts:q} -o {output.txt:q} -s {output.svg:q} -m {input.map:q} --formula={params.formula:q} -k {params.blocks} -K {params.blocks_key} -u {params.subject} -p {params.perms} -n {wildcards.model:q} -x {params.width} -y {params.height} --reference_levels={params.reference_levels:q} > {log:q} 2>&1"

rule beta_models:
   input:
      expand("data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt", sample=config["mysample"], dist=config["distances"], model=list(BETA_MODELS))

rule constrained_ordination:
   input:
      [f for s in config["mysample"] for (meth, d) in ORDINATIONS for model in BETA_MODELS
       for f in ("data/distance/ORDINATION/%s/%s–%s–%s.txt" % (s, meth, d, model), "data/plots/ordination_%s/%s–%s–%s.svg" % (s, meth, d, model))]
