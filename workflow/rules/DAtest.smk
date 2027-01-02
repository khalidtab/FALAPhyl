# The codes of DA_tests and paired_DA_tests. The ranking goes on without a method that cannot be scored on a table (da_scored()
# in da_custom_methods.R). A code that does not exist, or that DAtest never ranks when two groups are compared, is a mistake in
# the list: diff stops while Snakemake plans it and says what to change. So does paired_diff, but it leaves some of these codes
# to its design check (ids_paired_diff() in DAtest_pair.smk). The check is in their input functions, so that the other targets
# run whatever these lists hold.
import difflib
DA_CODES = ("ttt ttc ltt ltt2 ttr tta wil lia lic lli lli2 vli ds2 ds2x ere ere2 erq erq2 bay neb poi qpo znb zpo adx msf zig per sam " # DAtest
            "abc2 abc2r lin ma3a ma3p zic adxs CPLM ZICP ZSCP ZACP").split()                                       # da_custom_methods.R
DA_REFUSED = {code: "cannot be ranked: DAtest's spike-in leaves it out when two groups are compared"
              for code in "kru lrm llm llm2 lim aov lao lao2 aoa aoc fri qua lma lmc spe pea".split()}
DA_REFUSED["mva"] = "cannot be ranked: it needs the R package mvabund, which FALAPhyl's DAtest environment does not have"
DA_REFUSED["abc"] = "was replaced by abc2 (ANCOM-BC2)"

def check_da_codes(target, key, refused):
    if not config[key]:
        raise WorkflowError("Config key %s lists no method for %s. List at least one code, for example wil." % (key, target))
    wrong, names = [], {code.lower(): code for code in DA_CODES}
    for code in map(str, config[key]):
        if code in refused:
            wrong.append("%s %s" % (code, DA_REFUSED[code]))
        elif code not in DA_CODES and code not in DA_REFUSED:
            near = difflib.get_close_matches(code.lower(), names, 1)
            wrong.append("'%s' is not a method code%s" % (code, " (did you mean '%s'?)" % names[near[0]] if near else ""))
    if wrong:
        raise WorkflowError("%s cannot run with these methods (config key %s):\n  - %s\nCorrect or remove them. data/falaphyl.yaml lists the codes."
                            % (target, key, "\n  - ".join(wrong)))

# abc2 and abc2r run in rule testDA_abc2 (rules/ancombc2.smk), a copy of this rule that adds their settings and reads
# makeBiomForEffectSize's copy of each comparison: change both together.
rule testDA:
   conda:
      "../../workflow/envs/DAtest.yaml"
   input: # Input is from makeBiomForDAtest
      tsv="data/tmp/diff/DAtest–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diff/DAtest–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      testfile=report("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diff–{pairwiseCats}–{theTest}.tsv",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group} – {pairwiseCats}",
      labels={
              "Description": "{theTest} – Differential abundance for samples",
              "Data type": "Text file"})
   log: 
      "data/logs/testDA–{sample}–{group}–{pairwiseCats}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   params:
      reference_levels=lambda w: reference_arg([w.group])   # reference_levels.py
   message: "Differential abundance: Test {wildcards.theTest} for {wildcards.sample} – {wildcards.pairwiseCats}."
   shell:
      '''
      Rscript --vanilla workflow/scripts/DA_test.R -i {input.tsv:q} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -o {output.testfile:q} -t {wildcards.theTest} --reference_levels={params.reference_levels:q} --reference_map=data/{wildcards.sample}.txt > {log:q} 2>&1
      '''




# abc2 and abc2r run in rule testDA_done_abc2 (rules/ancombc2.smk), a copy of ids_testDA and testDA_done that lists
# makeBiomForEffectSize's comparisons: change both together.
def ids_testDA(wildcards):
    biom_pairwise_checkpoint_output = checkpoints.makeBiomForDAtest.get(**wildcards).output[0]    
    file_names = expand("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diff–{pairwiseCats}–{theTest}.tsv", sample=wildcards.sample, group=wildcards.group, theTest=wildcards.theTest, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample, pairwiseCats = glob_wildcards(os.path.join(biom_pairwise_checkpoint_output, "{pairwiseCats}.tsv")).pairwiseCats)
    return file_names

rule testDA_done: 
   input:
      ids_testDA
   output:
      temporary(touch("tmp/testDA_{sample}–{group}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}–done.txt"))


# abc2 and abc2r run in rule EffSizePowerTest_abc2 (rules/ancombc2.smk), a copy of this rule that adds their settings: change both together.
rule EffSizePowerTest:
   conda:
      "../../workflow/envs/DAtest.yaml"
   input: # Input from makeBiomForEffectSize
      tsv="data/tmp/diff/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diff/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      thefile="data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power/effectSize–{effectSize}–{theTest}/{pairwiseCats}.tsv"
   log:
      "data/logs/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–effectSize–{effectSize}–{theTest}–{pairwiseCats}.log"
   message: "Effect size power testing for {wildcards.sample} – {wildcards.pairwiseCats} – test {wildcards.theTest} – Effect size {wildcards.effectSize}"
   shell:
      '''
      Rscript --vanilla workflow/scripts/DA_effectsize.R -i {input.tsv:q} -t {wildcards.theTest} -e {wildcards.effectSize} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -p data/tmp/ -o {output:q} > {log:q} 2>&1 
      '''




def ids_EffSizePowerTest(wildcards):
    folders = checkpoints.makeBiomForEffectSize.get(**wildcards).output
    # Snakemake takes a temporary() folder that is missing (its job stopped in the last run, or data/tmp was deleted) as one that was made.
    # DA_EffectSize_plot would then run without a comparison and stop, and its results would be deleted. As its input, the folder is made again.
    missing = [str(folder) for folder in folders if not os.path.isdir(folder)]
    if missing:
        return missing
    biom_pairwise_checkpoint_output = folders[0]
    file_names = expand("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power/effectSize–{effectSize}–{theTest}/{pairwiseCats}.tsv", sample=wildcards.sample, group=wildcards.group, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample,theTest=config["DA_tests"], effectSize=config["DA_effectSize"], pairwiseCats = glob_wildcards(os.path.join(biom_pairwise_checkpoint_output, "{pairwiseCats}.tsv")).pairwiseCats)
    return file_names


rule DA_EffectSize_plot: 
   conda:
      "../../workflow/envs/ggpubr.yaml"
   input:
      ids_EffSizePowerTest
   output: 
      mytable ="data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power.txt",
      myAUC=report("data/plots/AUC–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group}",
      labels={
              "Description": "Area under the curve for differential abundance tests",
              "Data type": "svg file"}),
      myPower=report("data/plots/Power–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group}",
      labels={
              "Description": "Power for differential abundance tests",
              "Data type": "svg file"}),
      myFDR=report("data/plots/FDR–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group}",
      labels={
              "Description": "False discovery rate for differential abundance tests",
              "Data type": "svg file"}),
      myScore=report("data/plots/Score–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group}",
      labels={
              "Description": "Composite test scores for differential abundance",
              "Data type": "svg file"})
   params: # only the configured codes and effect sizes are plotted, as spelled in the effectSize–<N>–<code> folder names, and only this run's comparisons
      tests=",".join(expand("{theTest}", theTest=config["DA_tests"])),
      effect_sizes=",".join(expand("{effectSize}", effectSize=config["DA_effectSize"])),
      comparisons=lambda w, input: "/".join(sorted({os.path.splitext(os.path.basename(f))[0] for f in input}))
   log: 
      "data/logs/EffectSize_plot–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance: Plotting power analysis using {wildcards.sample}"
   shell:
      "mkdir -p ./data/plots | Rscript --vanilla workflow/scripts/DA_plot.R -i data/diff/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}/AUC_FDR_Power -o {output.mytable} -a {output.myAUC} -p {output.myPower} -f {output.myFDR} -s {output.myScore} --tests={params.tests:q} --effect_sizes={params.effect_sizes:q} --comparisons={params.comparisons:q} > {log} 2>&1 "




rule EffectSize_StatTest: 
   conda:
      "../../workflow/envs/dunn.yaml"
   input:
      mytable ="data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power.txt"
   output:
      dunnfile=report("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/nonparam_test_for_scores.txt",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – {sample} – {group}",
      labels={
              "Description": "Dunn's nonparametric test for the scores",
              "Data type": "Text file"})
   params:
      corrected="P.adjusted"   # in DA_dunn.R. For the files of earlier versions, see dunns_
   log: 
      "data/logs/DAscoresDunn–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance: Dunn's multiple comparisons) power analysis using {wildcards.sample}."
   shell:
      "Rscript --vanilla workflow/scripts/DA_dunn.R -i {input.mytable} -o {output.dunnfile} > {log} 2>&1 "





def ids_diff(wildcards):
    check_da_codes("diff", "DA_tests", DA_REFUSED)
    #first for effect size and second is testDA
    return (expand("data/diff/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/nonparam_test_for_scores.txt", sample=config["mysample"],group=config["group"],theTest=config["DA_tests"],minabund=config["DA_minabund"],minread=config["DA_minread"],minsample=config["DA_minsample"],effectSize=config["DA_effectSize"]) +
            expand("tmp/testDA_{sample}–{group}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}–done.txt", sample=config["mysample"],group=config["group"],theTest=config["DA_tests"],minabund=config["DA_minabund"],minread=config["DA_minread"],minsample=config["DA_minsample"]))

rule diff:
   input:
      ids_diff
