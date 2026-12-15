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
    return int(p) if isinstance(p, str) and p.strip().isdigit() else p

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
    if text.lower() in ("none", "false"):   # "False": YAML false after beta_diversity.smk turned beta_blocks into text
        return ""
    if text.lower() == "true":
        raise WorkflowError("Config key %s: true is not a mapping column; give the column of subjects (e.g. subject_ID), or none for free permutations." % key)
    return text

def _refused_formula(formula):
    r"""True when a beta_models formula calls Condition() (also spelled `Condition`(x), "Condition"(x) or vegan::Condition(x),
    or with a space or a line break before the bracket; a quoted or backticked name with an escape counts too, as R decodes
    it: `Cond\x69tion`(x) is Condition(x)), or has a '|' outside I(...), backticks and quotes: (1 | subject) would be
    evaluated as a logical OR, while I(age > 50 | smoking == "yes") is one. It reads the formula as R's parser does:
    strings, raw strings (r"(...)"), backticked names, %op% operators and comments (from # to the end of the line)."""
    s, i, word, depth, in_I = str(formula), 0, None, 0, []
    while i < len(s):
        c = s[i]
        if c in "\"'`":                              # a string or a backticked name: skip it, keep its text as the word
            j = i + 1
            while j < len(s) and s[j] != c:
                j += 2 if s[j] == "\\" else 1
            word, i = s[i + 1:j], j + 1
            continue
        if c.isspace():
            i += 1
            continue
        if c == "#":                                 # a comment, which R reads as a space
            i = s.find("\n", i) % (len(s) + 1)
            continue
        if c == "%":                                 # an operator such as %in%: one token, to the next %
            i = s.find("%", i + 1) % (len(s) + 1) + 1
            word = None
            continue
        m = re.match(r"[\w.]+", s[i:])
        raw = m and m.group() in ("r", "R") and re.match(r"""(["'])(-*)([(\[{])""", s[i + 1:])
        if raw:                                      # a raw string, r"(...)" or R'--[...]--': skip it to its closing delimiter
            end = {"(": ")", "[": "]", "{": "}"}[raw.group(3)] + raw.group(2) + raw.group(1)
            j = s.find(end, i + 1 + raw.end()) % (len(s) + 1)
            word, i = s[i + 1 + raw.end():j], j + len(end)
            continue
        if m:
            word, i = m.group(), i + m.end()
            continue
        if c == "(":
            if word == "Condition" or "\\" in (word or ""):
                return True
            depth += 1
            if word == "I":
                in_I.append(depth)
        elif c == ")":
            if in_I and in_I[-1] == depth:
                in_I.pop()
            depth -= 1
        elif c == "|" and not in_I:
            return True
        word, i = None, i + 1
    return False

BETA_MODELS = {m["name"]: m for m in (config.get("beta_models") or [])}
if len(BETA_MODELS) != len(config.get("beta_models") or []):
    raise WorkflowError("Config key beta_models: every model needs a unique name.")
for _name, _m in BETA_MODELS.items():
    for _key in ("formula",):
        if not _m.get(_key):
            raise WorkflowError("Config key beta_models: model '%s' has no %s." % (_name, _key))
    if _m.get("by", "margin") not in ("terms", "margin", "onedf", "none"):
        raise WorkflowError("Config key beta_models: model '%s' has by='%s'; use terms, margin, onedf or none." % (_name, _m.get("by")))
    if "–" in _name or "/" in _name:
        raise WorkflowError("Config key beta_models: model name '%s' must not contain '/' or an en dash." % _name)
    if _refused_formula(_m["formula"]):
        raise WorkflowError("Config key beta_models: model '%s' has Condition() or '|' in its formula; partial models are not supported (adonis2 has no Condition()). Put the covariate in the formula as a term." % _name)
    _perms = _permutations(_m)   # vegan 2.7-5 cannot test with fewer than 2
    if isinstance(_perms, bool) or not isinstance(_perms, int) or _perms < 2:
        raise WorkflowError("Config key beta_models: model '%s' has permutations: %s; use a whole number of at least 2 (999 by default)." % (_name, _perms))
    _blocks_setting(_m.get("blocks"), "beta_models (model '%s'): blocks" % _name)   # stops on several columns or true

def _model(wildcards):
    return BETA_MODELS[wildcards.model]

# Permutation blocks of a model (a mapping column of subjects, e.g. subject_ID for repeated measures): its own blocks;
# when that is absent, null or "", the top-level beta_blocks (which the beta target's PERMDISP and Dunn's test read too);
# when neither is set, free permutations. Read when the job is built, so a malformed beta_blocks stops only these jobs.
# The column is shell-quoted in params, not with {x:q}: Snakemake 7 renders an empty {x:q} as nothing, which left -k
# without its argument.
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

# Ordination (method, dist) pairs; "dist" is the input kind for rda (CLR / PhILR_coords) and cca (counts)
_ord = config.get("constrained_ordination") or {}
ORDINATIONS = []
if _ord.get("dbrda", False):
    ORDINATIONS += [("dbrda", d) for d in config["distances"]]
if _ord.get("rda", False):
    ORDINATIONS += [("rda", "CLR")] + ([("rda", "PhILR_coords")] if "PhILR" in config["distances"] else [])
if _ord.get("cca", False):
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
      "data/distance/beta_div/{sample}–{dist}.tsv"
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
      perms=lambda w: _permutations(_model(w))
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ADONIS2–{sample}–{dist}–{model}.txt"
   message: "Beta diversity - {wildcards.dist}: Calculating the adonis2 model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/beta_models.R -i {input} -o {output} -m data/{wildcards.sample}.txt -f {params.formula:q} -b {params.by} -k {params.blocks} -K {params.blocks_key} -u {params.subject} -p {params.perms} -n {wildcards.model:q} > {log} 2>&1"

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
      _ordination_input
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
      height=config["height"][0]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ORDINATION–{sample}–{method}–{dist}–{model}.txt"
   message: "Beta diversity - {wildcards.dist}: Constrained ordination ({wildcards.method}) for model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/constrained_ordination.R -t {wildcards.method} -i {input} -o {output.txt} -s {output.svg} -m data/{wildcards.sample}.txt -f {params.formula:q} -k {params.blocks} -K {params.blocks_key} -u {params.subject} -p {params.perms} -n {wildcards.model:q} -x {params.width} -y {params.height} > {log} 2>&1"

rule beta_models:
   input:
      expand("data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt", sample=config["mysample"], dist=config["distances"], model=list(BETA_MODELS))

rule constrained_ordination:
   input:
      [f for s in config["mysample"] for (meth, d) in ORDINATIONS for model in BETA_MODELS
       for f in ("data/distance/ORDINATION/%s/%s–%s–%s.txt" % (s, meth, d, model), "data/plots/ordination_%s/%s–%s–%s.svg" % (s, meth, d, model))]
