# Composition, core microbiome and UpSet plots, per grouping variable in `group`.
# Not part of rule all: it runs whenever its target "composition" is asked for, with the settings of the config block
# "composition" (shipped in data/falaphyl.yaml), so it has no on/off switch. A config file without that block (one from
# before this module) still parses; the target then has nothing to do and says so.

COMPOSITION_SETTINGS = ("top_n", "taxonomic_level", "core_prevalence", "core_detection")
COMPOSITION_ON = "composition" in config
_COMPOSITION_OFF_MESSAGE = None if COMPOSITION_ON else (  # shown by the target instead of finishing silently
    "Composition: nothing to do, because the config file has no composition block. "
    "Copy the composition block of data/falaphyl.yaml into it (README, section Composition).")
_composition = config.get("composition")
if _composition is None:  # no block, or an empty one ("composition:"): the defaults
    _composition = {}
if not isinstance(_composition, dict):
    raise WorkflowError("Config key composition must be a block of settings (%s), got '%s'." % (", ".join(COMPOSITION_SETTINGS), _composition))
_unknown = [k for k in _composition if k not in COMPOSITION_SETTINGS]
if _unknown:  # e.g. a misspelt setting, which would otherwise be ignored in favour of its default
    raise WorkflowError("Config key composition: unknown setting%s %s. The settings are %s. There is no on/off switch: "
                        "composition runs only when its target is asked for."
                        % ("s" if len(_unknown) > 1 else "", ", ".join("'%s'" % k for k in _unknown), ", ".join(COMPOSITION_SETTINGS)))
COMPOSITION = {
    # a YAML config gives numbers; `--config composition={...}` gives strings
    "taxonomic_level": _composition.get("taxonomic_level", "genus"),
    "top_n": _composition.get("top_n", 15),
    "core_prevalence": _composition.get("core_prevalence", 0.8),
    "core_detection": _composition.get("core_detection", 0.001),
}

def _composition_number(key, ok, rule, whole=False):
    value = COMPOSITION[key]
    try:
        number = float("nan") if isinstance(value, bool) else float(value)
    except (TypeError, ValueError):
        number = float("nan")
    if not (ok(number) and (number.is_integer() or not whole)):
        raise WorkflowError("Config key composition: %s must be %s, got '%s'." % (key, rule, value))
    return int(number) if whole else number

# Checked when the config is read, like the other blocks (the defaults always pass)
if COMPOSITION["taxonomic_level"] not in ("feature", "phylum", "class", "order", "family", "genus"):
    raise WorkflowError("Config key composition: taxonomic_level must be feature, phylum, class, order, family or genus, got '%s'." % COMPOSITION["taxonomic_level"])
COMPOSITION["top_n"] = _composition_number("top_n", lambda x: 1 <= x <= 16, "a whole number from 1 to 16", whole=True)
COMPOSITION["core_prevalence"] = _composition_number("core_prevalence", lambda x: 0 < x <= 1, "above 0 and at most 1")
COMPOSITION["core_detection"] = _composition_number("core_detection", lambda x: 0 <= x < 1, "at least 0 and below 1")

rule composition_: # Stacked bars of the top taxa (per sample and group means), a heatmap, the core taxa of each group level and their UpSet plot
   conda:
      "../../workflow/envs/composition.yaml"
   wildcard_constraints:
      group="[^/–]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      stacked=report("data/plots/composition_{sample}/stacked–{group}.svg",
      caption="../report/composition.rst",
      category="Composition",
      subcategory="Relative abundance",
      labels={
              "Description": "Stacked bars of the top taxa per sample",
              "Data type": "Plot - SVG",
              "Grouping category": "{group}"}),
      stacked_mean=report("data/plots/composition_{sample}/stacked_mean–{group}.svg",
      caption="../report/composition.rst",
      category="Composition",
      subcategory="Relative abundance",
      labels={
              "Description": "Stacked bars of the mean of each group level",
              "Data type": "Plot - SVG",
              "Grouping category": "{group}"}),
      heatmap=report("data/plots/composition_{sample}/heatmap–{group}.svg",
      caption="../report/composition.rst",
      category="Composition",
      subcategory="Relative abundance",
      labels={
              "Description": "Heatmap of the top taxa",
              "Data type": "Plot - SVG",
              "Grouping category": "{group}"}),
      upset=report("data/plots/composition_{sample}/upset_core–{group}.svg",
      caption="../report/composition.rst",
      category="Composition",
      subcategory="Core microbiome",
      labels={
              "Description": "UpSet plot of the core taxa shared between group levels",
              "Data type": "Plot - SVG",
              "Grouping category": "{group}"}),
      core=report("data/composition/{sample}/core–{group}.tsv",
      caption="../report/composition.rst",
      category="Composition",
      subcategory="Core microbiome",
      labels={
              "Description": "Core taxa of each group level",
              "Data type": "Text file",
              "Grouping category": "{group}"}),
      table=report("data/composition/{sample}/stacked–{group}.tsv",
      caption="../report/composition.rst",
      category="Composition",
      subcategory="Relative abundance",
      labels={
              "Description": "Relative abundance of the top taxa per sample (data of the stacked bars)",
              "Data type": "Text file",
              "Grouping category": "{group}"})
   params:
      level=COMPOSITION["taxonomic_level"],
      top_n=COMPOSITION["top_n"],
      prevalence=COMPOSITION["core_prevalence"],
      detection=COMPOSITION["core_detection"],
      width=config["width"][0],
      height=config["height"][0]
   log:
      "data/logs/composition–{sample}–{group}.txt"
   message: "Composition: Plotting the top {params.top_n} taxa and the core at {params.level} level for variable {wildcards.group} in {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/composition.R -i {input.tsv:q} -m {input.map:q} -g {wildcards.group:q} "
      "-l {params.level:q} -n {params.top_n} -p {params.prevalence} -d {params.detection} "
      "--stacked {output.stacked:q} --stacked_mean {output.stacked_mean:q} --heatmap {output.heatmap:q} --upset {output.upset:q} "
      "--core {output.core:q} --stacked_table {output.table:q} -x {params.width} -y {params.height} > {log:q} 2>&1"

rule composition:
   input:
      expand(["data/plots/composition_{sample}/stacked–{group}.svg",
              "data/plots/composition_{sample}/stacked_mean–{group}.svg",
              "data/plots/composition_{sample}/heatmap–{group}.svg",
              "data/plots/composition_{sample}/upset_core–{group}.svg",
              "data/composition/{sample}/core–{group}.tsv",
              "data/composition/{sample}/stacked–{group}.tsv"],
             sample=config["mysample"], group=config["group"]) if COMPOSITION_ON else []
   message: _COMPOSITION_OFF_MESSAGE
