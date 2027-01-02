# paired_diff. PAIRED_SUBJECT (config key subjectID) is set in make_tsv.smk, which the snakefile includes first.
# paired_DA_runs: spike-in runs per method, effect size and comparison (DAtest's R) for paired_diff; 20 when absent.
import re
def _paired_da_runs(value):
    given = value
    if value is None or value == []:
        return 20
    if isinstance(value, list) and len(value) == 1:
        value = value[0]
    if isinstance(value, str) and re.fullmatch("[0-9]+", value.strip()):  # --config paired_DA_runs=5 arrives as text in some versions
        value = int(value)
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise WorkflowError("Config key paired_DA_runs must be one whole number of at least 1, for example "
                            "paired_DA_runs: [20] (DAtest's default); it is %r." % (given,))
    return value

PAIRED_DA_RUNS = _paired_da_runs(config.get("paired_DA_runs"))

# abc2 and abc2r run in rule testDApair_abc2 (rules/ancombc2.smk), a copy of this rule that adds their settings: change both together.
rule testDApair:
   conda:
      "../../workflow/envs/DAtest.yaml"
   input:  # Input from makeBiomForEffectSizePaired, as for EffSizePowerTestPaired
      tsv="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      testfile=report("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diffPaired–{pairwiseCats}–{theTest}.tsv",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance – Patient-level analysis – {sample} – {group} – {pairwiseCats}",
      labels={
              "Description": "{theTest} – Differential abundance for paired samples",
              "Data type": "Text file"})
   params:
      subjectID=PAIRED_SUBJECT,
      reference_levels=lambda w: reference_arg([w.group])   # reference_levels.py
   log: 
      "data/logs/testDAPair–{sample}–{group}–{pairwiseCats}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance Paired: Test {wildcards.theTest} for {wildcards.sample} – {wildcards.pairwiseCats}"
   shell:
      '''
      Rscript --vanilla workflow/scripts/DApair_test.R -i {input.tsv:q} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -o {output.testfile:q} -t {wildcards.theTest} -u {params.subjectID} --reference_levels={params.reference_levels:q} --reference_map=data/{wildcards.sample}.txt > {log:q} 2>&1
      '''


def ids_testDApair(wildcards):
    # The comparisons that makeBiomForEffectSizePaired kept (it leaves out the ones it does not analyse, see
    # paired_design.txt). testDApair reads that checkpoint's copy of them, not makeBiomForDAtest's, which has them all.
    biom_pairwise_checkpoint_output = checkpoints.makeBiomForEffectSizePaired.get(sample=wildcards.sample, group=wildcards.group, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample).output[0]
    file_names = expand("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/diffPaired–{pairwiseCats}–{theTest}.tsv", sample=wildcards.sample, group=wildcards.group, theTest=wildcards.theTest, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample, pairwiseCats = glob_wildcards(os.path.join(biom_pairwise_checkpoint_output, "{pairwiseCats}.tsv")).pairwiseCats)
    return file_names

rule testDAPair_done: 
   input:
      ids_testDApair
   output:
      temporary(touch("tmp/testDAPair_{sample}–{group}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}–done.txt"))


# abc2 and abc2r run in rule EffSizePowerTestPaired_abc2 (rules/ancombc2.smk), a copy of this rule that adds their settings: change both together.
rule EffSizePowerTestPaired:
   conda:
      "../../workflow/envs/DAtest.yaml"
   input: # Input from makeBiomForEffectSize
      tsv="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.tsv",
      map="data/tmp/diffPaired/EffectSize–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–{theTest}/{pairwiseCats}.txt"
   output:
      thefile="data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power/effectSize–{effectSize}–{theTest}/{pairwiseCats}.tsv"
   params:
      subjectID=PAIRED_SUBJECT,
      runs=PAIRED_DA_RUNS
   log:
      "data/logs/EffectSizePair–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}–effectSize–{effectSize}–{theTest}–{pairwiseCats}.log"
   message: "Effect size power testing for {wildcards.sample} – {wildcards.pairwiseCats} – test {wildcards.theTest} – Effect size {wildcards.effectSize}"
   shell:
      '''
      Rscript --vanilla workflow/scripts/DApair_effectsize.R -i {input.tsv:q} -t {wildcards.theTest} -e {wildcards.effectSize} -m {input.map:q} -c {wildcards.group} -s {wildcards.minsample} -r {wildcards.minread} -a {wildcards.minabund} -u {params.subjectID} -p data/tmp/ --runs {params.runs} -o {output:q} > {log:q} 2>&1 
      '''


def ids_EffSizePairedPowerTest(wildcards):
    biom_pairwise_checkpoint_output = checkpoints.makeBiomForEffectSizePaired.get(**wildcards).output[0]    
    file_names = expand("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power/effectSize–{effectSize}–{theTest}/{pairwiseCats}.tsv", sample=wildcards.sample, group=wildcards.group, minabund=wildcards.minabund, minread=wildcards.minread, minsample=wildcards.minsample,theTest=config["paired_DA_tests"], effectSize=config["DA_effectSize"], pairwiseCats = glob_wildcards(os.path.join(biom_pairwise_checkpoint_output, "{pairwiseCats}.tsv")).pairwiseCats)
    return file_names


rule DA_EffectSizePaired_plot: 
   conda:
      "../../workflow/envs/ggpubr.yaml"
   input:
      ids_EffSizePairedPowerTest
   output: 
      mytable ="data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power.txt",
      myAUC=report("data/plots/AUCpaired–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance paired – {sample} – {group}",
      labels={
              "Description": "Area under the curve for differential abundance paired tests",
              "Data type": "svg file"}),
      myPower=report("data/plots/Powerpaired–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance paired – {sample} – {group}",
      labels={
              "Description": "Power for differential abundance paired tests",
              "Data type": "svg file"}),
      myFDR=report("data/plots/FDRpaired–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance paired – {sample} – {group}",
      labels={
              "Description": "False discovery rate for differential abundance paired tests",
              "Data type": "svg file"}),
      myScore=report("data/plots/Scorepaired–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.svg",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance paired – {sample} – {group}",
      labels={
              "Description": "Composite test scores for differential abundance paired tests",
              "Data type": "svg file"})
   params: # only the configured codes and effect sizes are plotted, as spelled in the effectSize–<N>–<code> folder names, and only this run's comparisons
      tests=",".join(expand("{theTest}", theTest=config["paired_DA_tests"])),
      effect_sizes=",".join(expand("{effectSize}", effectSize=config["DA_effectSize"])),
      comparisons=lambda w, input: "/".join(sorted({os.path.splitext(os.path.basename(f))[0] for f in input}))
   log: 
      "data/logs/EffectSizePaired_plot–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance Paired: Plotting power analysis using {wildcards.sample}"
   shell:
      "mkdir -p ./data/plots | Rscript --vanilla workflow/scripts/DA_plot.R -i data/diffpaired/{wildcards.sample}–{wildcards.group}–minAbd{wildcards.minabund}minR{wildcards.minread}minS{wildcards.minsample}/AUC_FDR_Power -o {output.mytable} -a {output.myAUC} -p {output.myPower} -f {output.myFDR} -s {output.myScore} --tests={params.tests:q} --effect_sizes={params.effect_sizes:q} --comparisons={params.comparisons:q} > {log} 2>&1 "




rule EffectSizePaired_StatTest: 
   conda:
      "../../workflow/envs/dunn.yaml"
   input:
      mytable ="data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/AUC_FDR_Power.txt"
   output:
      dunnfile=report("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/nonparam_test_for_scores.txt",
      caption="../report/DAtest_subject_test.rst",
      category="Differential abundance paired – {sample} – {group}",
      labels={
              "Description": "Dunn's nonparametric test for the scores",
              "Data type": "Text file"})
   params:
      corrected="P.adjusted"   # in DA_dunn.R. For the files of earlier versions, see dunns_
   log: 
      "data/logs/DAscoresDunn–{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}.txt"
   message: "Differential abundance Paired: Dunn's multiple comparisons) power analysis using {wildcards.sample}."
   shell:
      "Rscript --vanilla workflow/scripts/DA_dunn.R -i {input.mytable} -o {output.dunnfile} > {log} 2>&1 "





def ids_paired_diff(wildcards):
    # The other codes that paired_diff cannot rank (adx, msf and the like) are for the design check: see paired_design.txt
    check_da_codes("paired_diff", "paired_DA_tests", ("abc", "kru", "lrm", "llm", "llm2"))
    #first for effect size and second is testDA
    return (expand("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/nonparam_test_for_scores.txt", sample=config["mysample"],group=config["group"],theTest=config["paired_DA_tests"],minabund=config["DA_minabund"],minread=config["DA_minread"],minsample=config["DA_minsample"],effectSize=config["DA_effectSize"]) +
            expand("tmp/testDAPair_{sample}–{group}–{theTest}–minAbd{minabund}minR{minread}minS{minsample}–done.txt", sample=config["mysample"],group=config["group"],theTest=config["paired_DA_tests"],minabund=config["DA_minabund"],minread=config["DA_minread"],minsample=config["DA_minsample"]))

rule paired_diff:
   input:
      ids_paired_diff



rule paired_diff_design: # paired_design.txt of every sample, group and filter: the samples paired_diff uses and the methods that do not fit, without the DA jobs
   input:
      expand("data/diffpaired/{sample}–{group}–minAbd{minabund}minR{minread}minS{minsample}/paired_design.txt", sample=config["mysample"],group=config["group"],minabund=config["DA_minabund"],minread=config["DA_minread"],minsample=config["DA_minsample"])
