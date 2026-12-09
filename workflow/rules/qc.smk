# QC report (target "qc") and decontam (target "decontam").
# qc runs only when asked for. decontam is off unless config decontam: enabled is true. Its rules write
# data/{sample}_decontam.biom and .txt next to the raw inputs, so they are defined only while it is on: with it off
# (or with an older falaphyl.yaml without the block) nothing here can write or rebuild a file in data/.
# The user analyses the cleaned data by setting mysample to {sample}_decontam.
# Without the qc / decontam blocks the defaults below apply, so an older falaphyl.yaml still parses.
# Text options are shell-quoted here, not with {x:q}: Snakemake's :q turns an empty string into nothing, which leaves
# the option without its argument (e.g. neg_column: "" or DA_minabund: []).
import collections.abc
import shlex

for _block in ("qc", "decontam"):
    if not isinstance(config.get(_block) or {}, dict):
        raise WorkflowError("Config key %s must be a block of keys (see data/falaphyl.yaml)." % _block)
QC = {"rarefaction_steps": 50}
QC.update(config.get("qc") or {})
DECONTAM = {"enabled": False, "method": "prevalence", "neg_column": "neg_control", "neg_value": "yes",
            "conc_column": "dna_conc", "threshold": 0.1}
DECONTAM.update(config.get("decontam") or {})
if not isinstance(DECONTAM["enabled"], bool):
    raise WorkflowError("Config key decontam: enabled must be true or false (unquoted).")
if isinstance(QC["rarefaction_steps"], bool) or not isinstance(QC["rarefaction_steps"], int) or QC["rarefaction_steps"] < 2:
    raise WorkflowError("Config key qc: rarefaction_steps must be a whole number of at least 2.")
if DECONTAM["enabled"]:
    if DECONTAM["method"] not in ("prevalence", "frequency", "combined"):
        raise WorkflowError("Config key decontam: method is '%s'; use prevalence, frequency or combined." % DECONTAM["method"])
    if isinstance(DECONTAM["neg_value"], bool):
        raise WorkflowError('Config key decontam: neg_value must be quoted text such as "yes" (YAML reads an unquoted yes/no as true/false).')
    if isinstance(DECONTAM["threshold"], bool) or not isinstance(DECONTAM["threshold"], (int, float)) or not 0 <= DECONTAM["threshold"] <= 1:
        raise WorkflowError("Config key decontam: threshold must be a number from 0 to 1.")

def _qc_list(values):
    """A config list as expand() reads it: text or a single value (DA_minread: 5) counts as a one-item list."""
    if isinstance(values, str) or not isinstance(values, collections.abc.Iterable):
        values = [values]
    return list(values)

def _qc_join(values):
    """Comma-joined and shell-quoted, so an empty list still reaches the script as ''."""
    return shlex.quote(",".join(str(v) for v in _qc_list(values)))

rule qc_report_: # Reads, observed features and Good's coverage per sample, depth histogram, rarefaction curves, and what the DA prefilter keeps
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      depth="data/qc/{sample}/depth_summary.tsv",
      filter="data/qc/{sample}/DA_filter_effect.tsv",
      histogram="data/plots/qc_{sample}/depth_histogram.svg",
      curves="data/plots/qc_{sample}/rarefaction_curves.svg"
   params: # read when the qc job is built, so a malformed key can stop only this job, not the parse of every target
      groups=lambda wildcards: _qc_join(config["group"]),
      steps=QC["rarefaction_steps"],
      minabund=lambda wildcards: _qc_join(config["DA_minabund"]),
      minread=lambda wildcards: _qc_join(config["DA_minread"]),
      minsample=lambda wildcards: _qc_join(config["DA_minsample"]),
      width=lambda wildcards: _qc_list(config["width"])[0],
      height=lambda wildcards: _qc_list(config["height"])[0]
   log:
      "data/logs/qc–{sample}.txt"
   message: "QC: sequencing depth, rarefaction and DA prefilter effect for {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/qc_report.R -i {input.tsv} -m {input.map} -g {params.groups} -n {params.steps} -a {params.minabund} -r {params.minread} -s {params.minsample} -d {output.depth} -f {output.filter} -p {output.histogram} -c {output.curves} -x {params.width} -y {params.height} > {log} 2>&1"

if DECONTAM["enabled"]:
    rule decontam_: # Score each feature as a contaminant (decontam); write the table without contaminants and negative controls
       conda:
          "../../workflow/envs/decontam.yaml"
       input:
          tsv="data/tsv/{sample}.tsv",
          map="data/{sample}.txt"
       output:
          scores="data/qc/{sample}/decontam_scores.tsv",
          tsv=temp("data/tmp/decontam/{sample}_decontam.tsv"),
          map="data/{sample}_decontam.txt"
       params:
          method=DECONTAM["method"],
          neg_column=shlex.quote(str(DECONTAM["neg_column"] or "")),
          neg_value=shlex.quote(str(DECONTAM["neg_value"])),
          conc_column=shlex.quote(str(DECONTAM["conc_column"] or "")),
          threshold=DECONTAM["threshold"]
       log:
          "data/logs/decontam–{sample}.txt"
       message: "decontam ({params.method}): scoring contaminants in {wildcards.sample}"
       shell:
          "Rscript --vanilla ./workflow/scripts/decontam.R -i {input.tsv} -m {input.map} -t {params.method} -n {params.neg_column} -v {params.neg_value} -c {params.conc_column} -p {params.threshold} -s {output.scores} -o {output.tsv} -b {output.map} > {log} 2>&1"

    rule decontam_biom: # The cleaned table as biom, so the pipeline can run on {sample}_decontam
       conda:
          "../../workflow/envs/biom.yaml"
       input:
          "data/tmp/decontam/{sample}_decontam.tsv"
       output:
          "data/{sample}_decontam.biom"
       log:
          "data/logs/decontam_biom–{sample}.txt"
       message: "decontam: writing data/{wildcards.sample}_decontam.biom"
       shell:
          'biom convert -i {input} -o {output} --to-json --table-type="OTU table" > {log} 2>&1'

rule qc:
   input:
      expand(["data/qc/{sample}/depth_summary.tsv", "data/qc/{sample}/DA_filter_effect.tsv",
              "data/plots/qc_{sample}/depth_histogram.svg", "data/plots/qc_{sample}/rarefaction_curves.svg"], sample=config["mysample"])

rule decontam:
   input:
      expand(["data/qc/{sample}/decontam_scores.tsv", "data/{sample}_decontam.biom", "data/{sample}_decontam.txt"],
             sample=config["mysample"]) if DECONTAM["enabled"] else []
