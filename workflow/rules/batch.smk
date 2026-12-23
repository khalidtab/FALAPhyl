# Batch effects: is a batch column (sequencing run, plate, kit, ...) confounded with each `group` column, and how much of
# each distance does it explain? Optionally (correct: true), batch-corrected counts from MMUPHin::adjust_batch.
# Off while config "batch: column" is empty or the block is absent: no batch rule is defined and the target "batch"
# resolves to nothing. The correction rules exist only with "correct: true". With "correct: false" (the follow-on run
# with mysample: {sample}_batchcorrected), the corrected .biom and .txt are plain inputs that no rule re-runs or deletes,
# whatever changes in group, batch or the mapping file.

BATCH = config_block(config.get("batch"), "Config key batch", ("column", "correct"))
_batch_column = config_list(BATCH.get("column"))   # one column, also when it is given as a list
if len(_batch_column) > 1:
    raise WorkflowError("Config key batch: column takes one value, got a list of %d (%s)." % (len(_batch_column), ", ".join(map(str, _batch_column))))
BATCH_COLUMN = str((_batch_column or [""])[0] or "").strip()
BATCH_CORRECT = config_flag(BATCH.get("correct"), "Config key batch: correct")
if BATCH_CORRECT and not BATCH_COLUMN:
    raise WorkflowError("Config key batch: correct is true but batch: column is empty; name the batch column of the mapping file.")

if BATCH_COLUMN:
    rule batch_diagnostics_: # Association of the batch with each group (contingency table, Fisher's exact or chi-square test, Cramer's V) and adonis2 R2 of the batch on each distance, with a PCoA coloured by batch
       conda:
          "../../workflow/envs/mmuphin.yaml"
       wildcard_constraints:
          sample="[^/]+"
       input:
          dist=expand("data/distance/beta_div/{{sample}}–{dist}.tsv", dist=config["distances"]),
          map="data/{sample}.txt"
       output:
          tsv=report("data/batch/{sample}/batch_diagnostics.tsv",
          category="Batch effects",
          labels={
                  "Description": "Batch vs each group (Fisher's exact or chi-square, Cramer's V, CONFOUNDED flag) and adonis2 R2 of the batch",
                  "Data type": "Text file"}),
          svg=[report("data/plots/batch_{sample}/PCoA_batch–%s.svg" % d,
          category="Batch effects",
          labels={
                  "Description": "PCoA coloured by batch",
                  "Data type": "Plot - SVG",
                  "Distance type": d}) for d in config["distances"]]
       params:
          dists=",".join(config["distances"]),
          inputs=lambda wildcards, input: ",".join(input.dist),
          svgs=lambda wildcards, output: ",".join(output.svg),
          groups=",".join(config["group"]),
          column=BATCH_COLUMN,
          correct="TRUE" if BATCH_CORRECT else "FALSE",
          width=config["width"][0],
          height=config["height"][0]
       resources:
          mem_mb=get_mem_mb
       log:
          "data/logs/batch_diagnostics–{sample}.txt"
       message: "Batch effects: Checking the batch column {params.column} against {params.groups} in {wildcards.sample}"
       shell:
          "Rscript --vanilla ./workflow/scripts/batch_effects.R -t diagnose -i {params.inputs:q} -d {params.dists:q} -m {input.map:q} -b {params.column:q} -g {params.groups:q} -c {params.correct} -o {output.tsv:q} -s {params.svgs:q} -x {params.width} -y {params.height} > {log} 2>&1"

if BATCH_CORRECT:  # implies BATCH_COLUMN (checked above)
    rule batch_correct_: # Batch-corrected counts (MMUPHin::adjust_batch, the group columns kept as covariates) and the mapping file of the corrected samples
       conda:
          "../../workflow/envs/mmuphin.yaml"
       wildcard_constraints:
          sample="[^/]+"
       input:
          tsv="data/tsv/{sample}.tsv",
          map="data/{sample}.txt",
          # Not read: the correction waits for the diagnostics, so they are written even when it stops (a batch it cannot
          # correct). A plain input, not ancient(): with ancient(), Snakemake 7 skips this job's own rerun check whenever
          # the diagnostics re-run too (e.g. after a change of group).
          diag=rules.batch_diagnostics_.output.tsv
       output:
          tsv="data/batch/{sample}/batchcorrected_counts.tsv",
          map="data/{sample}_batchcorrected.txt"
       params:
          groups=",".join(config["group"]),
          column=BATCH_COLUMN
       resources:
          mem_mb=get_mem_mb
       log:
          "data/logs/batch_correct–{sample}.txt"
       message: "Batch effects: Correcting the counts of {wildcards.sample} for the batch column {params.column} (MMUPHin)"
       shell:
          "Rscript --vanilla ./workflow/scripts/batch_effects.R -t correct -i {input.tsv:q} -m {input.map:q} -b {params.column:q} -g {params.groups:q} -o {output.tsv:q} -a {output.map:q} > {log} 2>&1"

    rule batch_corrected_biom: # The corrected counts as a biom file; the rest of the pipeline runs on them with mysample: {sample}_batchcorrected
       conda:
          "../../workflow/envs/biom.yaml"
       wildcard_constraints:
          sample="[^/]+"
       input:
          tsv=rules.batch_correct_.output.tsv,
          source="data/{sample}.biom"   # the taxonomy and other metadata of the features
       output:
          "data/{sample}_batchcorrected.biom"
       log:
          "data/logs/batch_biom–{sample}.txt"
       message: "Batch effects: Writing the batch-corrected biom file of {wildcards.sample}"
       shell:
          "python ./workflow/scripts/tsv_to_biom.py {input.tsv:q} {input.source:q} {output:q} > {log:q} 2>&1"

BATCH_TARGETS = []
if BATCH_COLUMN:
    BATCH_TARGETS += expand("data/batch/{sample}/batch_diagnostics.tsv", sample=config["mysample"])
    BATCH_TARGETS += expand("data/plots/batch_{sample}/PCoA_batch–{dist}.svg", sample=config["mysample"], dist=config["distances"])
    if BATCH_CORRECT:
        BATCH_TARGETS += expand("data/{sample}_batchcorrected.{ext}", sample=config["mysample"], ext=["biom", "txt"])

rule batch:
   input:
      BATCH_TARGETS
