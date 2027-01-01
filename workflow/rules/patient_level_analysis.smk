# paired_alpha and paired_beta. The subject column (config key subjectID) is the param that earlier versions recorded, a list with the name as it is,
# so that an update makes no finished result again. Only a name with a space, or with a sign that can mean something to bash, is in quotes instead.
# (After a block, subjectID: {subject_ID}, they are made again once: earlier versions did not see an edit of that column.)
# Several names are given as one, "patient, tooth": the scripts stop, as there is no such column, and name it.
import re
_subject = ", ".join(str(name) for name in config_list(config.get("subjectID")) if name is not None)
SUBJECT_PARAM = [_subject if re.fullmatch(r"(?!#)[\w#@%+=:,./\-\x80-\U0010ffff]+", _subject, re.ASCII) else shlex.quote(_subject)]   # shlex.quote() alone puts an accent and Subject# in quotes, which need none

def _paired_key(wildcards, spaces=False):
    """mapping_key() of the group and the subject. Versions from before 1 January 2027, and the first one of that day, read subjects as numbers, with 15 digits, so 1.1 and 1.10 were one subject,
    and two numbers of 16 digits could be one: with such subjects the key is another one, and their finished results are made again. With spaces=True, also when
    a name has a space before or behind it in some rows only: friedman.R took "p7" and "p7 " for two subjects."""
    key = mapping_key(wildcards.sample, [wildcards.group] + config_list(config.get("subjectID")))
    if key.endswith("mapping file"):   # there is none, or it cannot be read: the job says so
        return key
    header, rows = mapping_table(wildcards.sample)
    names = header if _subject in header else [r_spelling(name) for name in header]   # as mapping_key(): subjectID can be in R's spelling
    cells = {row[names.index(_subject)] for row in rows if row[names.index(_subject)].strip() not in ("", "NA")} if _subject in names else set()
    subjects = {cell.strip() for cell in cells}
    one_number = all(_RL_NUMBER.match(name) for name in subjects) and len({"%.15g" % float(name) for name in subjects}) < len(subjects)   # _RL_NUMBER: reference_levels.py
    return key + ", subjects as text" if one_number or spaces and len(subjects) < len(cells) else key

def get_mem_mb(wildcards, attempt):
    return attempt * 1000

rule patient_level_alpha_comparison:
   conda: "../../workflow/envs/ggpubr.yaml"
   input:
      rules.alpha_div_calc.output
   output: 
      plots=report(directory("data/plots/patientlvl_alphaDiv_{sample}–{group}–{alpha}/"),
      caption="../report/ptlvl_alpha.rst",
      category="Patient-level analysis",
      patterns=["{name}.svg"],
      subcategory="Alpha – {alpha}",
      labels={
              "Data type": "Plot",
              "Comparison": "{name}",
              "Method": "{alpha}",
              "Grouping category": "{group}"})
   params:
      mapping=_paired_key,
      subjectID=SUBJECT_PARAM,
      reference_levels=lambda w: reference_arg([w.group])   # reference_levels.py
   log:
      "data/logs/ptlevel_alpha–{sample}–{group}–{alpha}.txt"
   message: "{wildcards.alpha} Alpha diversity Patient-level calculations for {wildcards.sample}"
   shell:
      " mkdir {output} && "
      "Rscript --vanilla ./workflow/scripts/alpha_div_subjectlevel_nonparam.R -i {input} -g {wildcards.group} -m data/{wildcards.sample}.txt -p {params.subjectID} -o {output} --reference_levels={params.reference_levels:q} > {log} 2>&1 "

      
      
rule patient_level_betapart: 
   conda: "../../workflow/envs/ggpubr.yaml"
   input:
      repl=rules.betapart_matrix.output.repl,
      norepl=rules.betapart_matrix.output.norepl,
      jac=rules.betapart_matrix.output.bray
   resources:
      mem_mb=get_mem_mb
   output: 
      plots=report(directory("data/plots/patientlvl_betapart_{sample}–{group}–{distance}/"),
      caption="../report/ptlvl_beta.rst",
      category="Patient-level analysis",
      patterns=["{name}.svg"],
      subcategory="Beta – {distance} breakdown",
      labels={
              "Data type": "Plot",
              "Comparison": "{name}",
              "Method": "{distance}",
              "Grouping category": "{group}"})
   params:
      mapping=_paired_key,
      subjectID=SUBJECT_PARAM
   log:
      "data/logs/ptlevel_beta–{sample}–{distance}–{group}.txt"
   message: "Betapart {wildcards.distance} Patient-level calculations for {wildcards.sample}"
   shell:
      " mkdir {output} && "
      " Rscript --vanilla ./workflow/scripts/betapart_subjectlevel.R -i {input.jac} -r {input.repl} -n {input.norepl} -m data/{wildcards.sample}.txt -c {wildcards.group} -p {params.subjectID} -o {output} -d {wildcards.distance} > {log} 2>&1 "

rule friedman: # Friedman's and Dunn's tests of the distances between the samples of a subject
   conda: "../../workflow/envs/dunn.yaml"
   input:
      rules.beta_div.output.tsv
   output: 
      report("data/distance/PerGroupDistCompare/{sample}/friedman–{dist}–{group}.txt",
      category="Beta diversity",
      subcategory="{dist}",
      labels={
              "Description": "Friedman's nonparametric test and Dunn's multiple comparisons of the distances between the groups",
              "Data type": "Text file",
              "Distance type": "{dist}",
              "Grouping category": "{group}"})
   log:
      "data/logs/Friendman_Dunn_{sample}–{dist}–{group}.log"
   message: "Beta diversity - {wildcards.dist}: Calculating distances between groups based on Friedman's nonparametric test, then performing Dunn's multiple comaparison for variable {wildcards.group} in {wildcards.sample}"
   params:
      mapping=lambda wildcards: _paired_key(wildcards, spaces=True),
      subjectID=SUBJECT_PARAM,
      corrected="P.adjusted"   # in friedman.R. For the files of earlier versions, see dunns_
   shell:
      "Rscript --vanilla ./workflow/scripts/friedman.R -i {input} -o {output} -m data/{wildcards.sample}.txt -c {wildcards.group} -s {params.subjectID} > {log} 2>&1 "

rule paired_beta:
   input:
      expand("data/plots/patientlvl_betapart_{sample}–{group}–{distance}/",   sample=config["mysample"],group=config["group"],distance=["bray","jaccard"]),
      expand("data/distance/PerGroupDistCompare/{sample}/friedman–{dist}–{group}.txt",sample=config["mysample"],group=config["group"],dist=config["distances"])

rule paired_alpha:
   input:
      expand("data/plots/patientlvl_alphaDiv_{sample}–{group}–{alpha}/",  sample=config["mysample"],group=config["group"],alpha=config["alpha"])
