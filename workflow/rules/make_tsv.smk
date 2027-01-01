rule biom_to_tsv: # Since qiime requires a specific biom format (either V100/json or V210/hdf5), we can take the generic biom file, and force it to be a json, then import it to qiime as an artifact
   conda:
        "../../workflow/envs/biom.yaml"
   input:
        "data/{sample}.biom"
   output:
        "data/tsv/{sample}_full.tsv"
   message: "Generating temporary tsv files of the biom file for {wildcards.sample}"
   shell:
      "mkdir -p data/tsv &&"
      "biom convert -i {input} -o {output} --to-tsv "

rule filter_biom: # Remove samples that are not in the mapping file
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   input:
      "data/tsv/{sample}_full.tsv"
   output:
      "data/tsv/{sample}.tsv"
   params:
      # mapping_file.py: a sample added to or removed from the mapping file remakes the table. When this job stops on a mistake in the sample
      # IDs, Snakemake deletes the table and its record. So a job that reads the table but not the mapping file has this param too: after the
      # correction, only that job can tell that the samples are others.
      samples=lambda w: mapping_key(w.sample, [])
   message: "Removing any samples from the biom file that is not part of the mapping file for {wildcards.sample}"
   shell: 
      "Rscript --vanilla ./workflow/scripts/filter_biom.R -i {input} -o {output} -m data/{wildcards.sample}.txt "

import re
rule biom_and_meta: # The count table and the mapping file of one sample, for the report
   conda:
      "../../workflow/envs/biom.yaml"
   wildcard_constraints:
      sample="|".join(re.escape(str(sample)) for sample in config_list(config["mysample"]))   # data/tmp/ has other .txt files too
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      biom=report("data/biom/{sample}_temp.biom",
             category="Biom file",
             subcategory="Input files",
             labels={"Data type": "Count table in BIOM-format"}),
      metadata=report("data/tmp/{sample}.txt",
             category="Mapping file",
             subcategory="Input files",
             labels={"Data type": "Mapping file"})
   shell:
      'biom convert -i {input.tsv} -o {output.biom} --to-json --table-type="OTU table" && cp {input.map} {output.metadata}'

rule include_biom_and_meta:
   input:
      expand("data/biom/{sample}_temp.biom",sample=config["mysample"]),
      expand("data/tmp/{sample}.txt",sample=config["mysample"])

# For the params of the three checkpoints below, and of abc2's rules in ancombc2.smk: the checkpoints split the table by the
# mapping file, and the DA jobs read the group, the subject (paired_diff) and abc2's covariates. So when the samples or one of
# these columns change in the mapping file, the split is made again and the DA jobs run again (mapping_key(): mapping_file.py;
# ABC2: ancombc2.smk).
def _split_key(wildcards, codes, subject=None):
    columns = [wildcards.group, subject]
    if "abc2" in codes or "abc2r" in codes:
        columns += [text.strip("`") for kind, text, _ in _formula_tokens(ABC2["covariates"]) if kind in ("word", "name")]
    key = mapping_key(wildcards.sample, columns)
    if subject and not key.endswith("mapping file"):   # else there is none, or it cannot be read: the job says so
        header, rows = mapping_table(wildcards.sample); as_r = r_spelling(subject)
        alike = [i for i, name in enumerate(header) if r_spelling(name) == as_r]
        used = next((i for i in alike if header[i] == as_r), alike[0] if alike else None)   # the split file has R's names: a column with just this one keeps it, else the first one gets it
        if any(row[i] != row[used] for i in alike if header[i] == subject for row in rows):
            raise WorkflowError("The mapping file data/%s.txt has the columns '%s', which have the same name for paired_diff (%s), and it would use %s. "
                                "Give each of them a name of its own in the mapping file, and write the one with the subjects in subjectID."
                                % (wildcards.sample, "' and '".join(header[i] for i in alike), as_r, "the first" if header[used] == subject else "'%s'" % header[used]))
    return key

checkpoint makeBiomForEffectSize: # EffectSize
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   input:
      "data/tsv/{sample}.tsv"
   output:
      temporary(directory(expand("data/tmp/diff/EffectSize–{{sample}}–{{group}}–minAbd{{minabund}}minR{{minread}}minS{{minsample}}–{theTest}/",theTest=config["DA_tests"])))
   params:
      theTest=config['DA_tests'],
      mapping=lambda w: _split_key(w, config["DA_tests"])
   log:
      "data/logs/pairwiseBiom–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Filtering biom files of {wildcards.sample} as pairwise comparisons of the variables of {wildcards.group}, and creating temporary files for each test to avoid any file access clashes"
   shell:
      '''
      rm -rf data/tmp/difftmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}  # only the temporary folder of this job: others may run at the same time
      mkdir -p {output} data/tmp/difftmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}
      Rscript --vanilla workflow/scripts/pairwise_biom.R -i {input} -m data/{wildcards.sample}.txt -g {wildcards.group} -o data/tmp/difftmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample} 2>&1 | tee {log}
      IFS=$"\n"  # Newline-separated list, in case test names contain spaces
      
      items=({params.theTest})
      
      # Loop through each DA test method
      for item in "${{items[@]}}"; do
      # Create target directory for the test
      target_dir="data/tmp/diff/EffectSize–{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}–$item"
      mkdir -p "$target_dir"
      
      # Loop through each file in the temp diff directory
      for filepath in data/tmp/difftmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}/*; do
      filename_with_ext=$(basename "$filepath")
      extension="${{filename_with_ext##*.}}"      # File extension
      filename="${{filename_with_ext%.*}}"        # Filename without extension
      
      # Construct new name and copy
      cp "$filepath" "$target_dir/${{filename}}.${{extension}}"
      done
      done
      
      # Cleanup
      rm -r data/tmp/difftmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}
      unset IFS
      '''

# paired_diff's subject column (config key subjectID): a one-item list or a plain value; "" when it is empty or absent, so
# that the workflow still parses and the paired design check (DApair_design.R) stops paired_diff with the reason.
# PAIRED_SUBJECT is the column as one shell word, for the paired rules here and in DAtest_pair.smk.
import shlex
def _paired_subject(value):
    if isinstance(value, list):
        value = value[0] if value else None
    return "" if value is None else str(value)

PAIRED_SUBJECT = shlex.quote(_paired_subject(config.get("subjectID")))
if len(config.get("subjectID") or []) > 1:
    print("NOTE: config key subjectID names %d columns (%s), but a subject is one column: paired_alpha and paired_beta stop, and paired_diff and netcomi use the first. "
          "To pair samples by all of them, add a column to the mapping file that joins them." % (len(config["subjectID"]), ", ".join(map(str, config["subjectID"]))), file=sys.stderr)

checkpoint makeBiomForEffectSizePaired: # EffectSize
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   input:
      "data/tsv/{sample}.tsv"
   output:
      dirs=temporary(directory(expand("data/tmp/diffPaired/EffectSize–{{sample}}–{{group}}–minAbd{{minabund}}minR{{minread}}minS{{minsample}}–{theTest}/",theTest=config["paired_DA_tests"]))),
      design="data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/paired_design.txt"
   params:
      theTest=config['paired_DA_tests'],
      tests=",".join(expand("{theTest}", theTest=config["paired_DA_tests"])),
      subjectID=PAIRED_SUBJECT,
      mapping=lambda w: _split_key(w, config["paired_DA_tests"], _paired_subject(config.get("subjectID")))
   log:
      "data/logs/pairedDesign–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Filtering biom files of {wildcards.sample} as pairwise comparisons of the variables of {wildcards.group}, and creating temporary files for each test to avoid any file access clashes"
   shell:
      '''
      rm -rf data/tmp/diffPairedtmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}  # only the temporary folder of this job: others may run at the same time
      mkdir -p {output.dirs} data/tmp/diffPairedtmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}
      Rscript --vanilla workflow/scripts/pairwise_biom.R -i {input} -m data/{wildcards.sample}.txt -g {wildcards.group} -o data/tmp/diffPairedtmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample} 2>&1 | tee {log}
      # Paired design: writes paired_design.txt (also shown here and in the log), removes the comparisons it does not
      # analyse (see that file), and stops when the subject column is unusable or no comparison is left
      Rscript --vanilla workflow/scripts/DApair_design.R -d data/tmp/diffPairedtmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample} -c {wildcards.group} -u {params.subjectID} --tests={params.tests:q} -o {output.design} 2>&1 | tee -a {log}
      IFS=$"\n"  # Newline-separated list, in case test names contain spaces
      
      items=({params.theTest})
      
      # Loop through each DA test method
      for item in "${{items[@]}}"; do
      # Create target directory for the test
      target_dir="data/tmp/diffPaired/EffectSize–{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}–$item"
      mkdir -p "$target_dir"
      
      # Loop through each file in the temp diff directory
      for filepath in data/tmp/diffPairedtmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}/*; do
      filename_with_ext=$(basename "$filepath")
      extension="${{filename_with_ext##*.}}"      # File extension
      filename="${{filename_with_ext%.*}}"        # Filename without extension
      
      # Construct new name and copy
      cp "$filepath" "$target_dir/${{filename}}.${{extension}}"
      done
      done
      
      # Cleanup
      rm -r data/tmp/diffPairedtmp/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}
      unset IFS
      '''

checkpoint makeBiomForDAtest: # DAtest
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   wildcard_constraints: # else the files in this folder match its name too: Snakemake deletes them as temporary, and testDA never runs again
      minsample="[^/]+",
      theTest="[^/]+"
   input:
      "data/tsv/{sample}.tsv"
   output:
      temporary(directory("data/tmp/diff/DAtest–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/"))
   params: # not read by the script: a change of one of them makes the split again, and testDA after it
      mapping=lambda w: _split_key(w, []),   # abc2 reads the split of makeBiomForEffectSize
      reference_levels=lambda w: reference_arg([w.group])   # reference_levels.py
   log:
      "data/logs/pairwiseBiom–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}.txt"
   message: "Filtering biom files of {wildcards.sample} as pairwise comparisons of the variables of {wildcards.group}"
   shell:
      " mkdir -p {output} && "
      " Rscript --vanilla workflow/scripts/pairwise_biom.R -i {input} -m data/{wildcards.sample}.txt -g {wildcards.group} -o {output} 2>&1 | tee {log} "

