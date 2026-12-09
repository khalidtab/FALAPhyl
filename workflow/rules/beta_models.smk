# Multi-variable PERMANOVA (vegan::adonis2) and optional constrained ordination (dbRDA / RDA / CCA).
# Everything here is off unless config "beta_models" (a list of models) and "constrained_ordination" (flags) are set;
# with the blocks absent or empty the targets below resolve to nothing.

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

def _model(wildcards):
    return BETA_MODELS[wildcards.model]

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
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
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
      blocks=lambda w: _model(w).get("blocks", "") or "",
      perms=lambda w: _model(w).get("permutations", 999)
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ADONIS2–{sample}–{dist}–{model}.txt"
   message: "Beta diversity - {wildcards.dist}: Calculating the adonis2 model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/beta_models.R -i {input} -o {output} -m data/{wildcards.sample}.txt -f {params.formula:q} -b {params.by} -k {params.blocks:q} -p {params.perms} -n {wildcards.model:q} > {log} 2>&1"

def _ordination_input(wildcards):
    if wildcards.method == "dbrda":
        return "data/distance/beta_div/%s–%s.tsv" % (wildcards.sample, wildcards.dist)
    if wildcards.dist == "PhILR_coords":
        return "data/distance/beta_div/%s–PhILR_coords.tsv" % wildcards.sample
    return "data/tsv/%s.tsv" % wildcards.sample

rule constrained_ordination_: # dbRDA on a distance matrix, RDA on CLR counts or PhILR coordinates, CCA on counts, each constrained by a beta_models formula
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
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
      blocks=lambda w: _model(w).get("blocks", "") or "",
      perms=lambda w: _model(w).get("permutations", 999),
      width=config["width"][0],
      height=config["height"][0]
   resources:
      mem_mb=get_mem_mb
   log:
      "data/logs/ORDINATION–{sample}–{method}–{dist}–{model}.txt"
   message: "Beta diversity - {wildcards.dist}: Constrained ordination ({wildcards.method}) for model {wildcards.model} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/constrained_ordination.R -t {wildcards.method} -i {input} -o {output.txt} -s {output.svg} -m data/{wildcards.sample}.txt -f {params.formula:q} -k {params.blocks:q} -p {params.perms} -n {wildcards.model:q} -x {params.width} -y {params.height} > {log} 2>&1"

rule beta_models:
   input:
      expand("data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt", sample=config["mysample"], dist=config["distances"], model=list(BETA_MODELS))

rule constrained_ordination:
   input:
      [f for s in config["mysample"] for (meth, d) in ORDINATIONS for model in BETA_MODELS
       for f in ("data/distance/ORDINATION/%s/%s–%s–%s.txt" % (s, meth, d, model), "data/plots/ordination_%s/%s–%s–%s.svg" % (s, meth, d, model))]
