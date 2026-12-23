# Source tracking (FEAST and/or SourceTracker2): the share of each sink sample that resembles each source environment,
# plus an Unknown share. Off unless config "source_tracking" switches an engine on (feast / sourcetracker2: true); with
# the block absent or both engines off, the target source_tracking resolves to nothing.
# Jobs: source_tracking_design checks the mapping columns once -> one job per engine x analysis (sink | loo) x run
# -> source_tracking_summary_ per engine (mean and SD over runs, leave-one-out table, plots, compare_by tests).
import re
import shlex

ST = {"feast": False, "sourcetracker2": False, "sourcesink_column": "SourceSink", "env_column": "Env", "id_column": "",
      "rarefaction_depth": 1000, "runs": 5, "compare_by": ""}
ST.update(config_block(config.get("source_tracking"), "Config key source_tracking", ST))
for _k in ("feast", "sourcetracker2"):
    ST[_k] = config_flag(ST[_k], "Config key source_tracking: %s" % _k)
ST_ENGINES = [e for e in ("feast", "sourcetracker2") if ST[e]]
if ST_ENGINES:
    for _k, _min in (("runs", 1), ("rarefaction_depth", 0)):
        if isinstance(ST[_k], str) and re.fullmatch("[0-9]+", ST[_k].strip()):   # --config passes values as text
            ST[_k] = int(ST[_k])
        if isinstance(ST[_k], bool) or not isinstance(ST[_k], int) or ST[_k] < _min:
            raise WorkflowError("Config key source_tracking: %s must be a whole number of at least %d, not %r." % (_k, _min, ST[_k]))
    for _k in ("sourcesink_column", "env_column", "id_column", "compare_by"):   # column names as text; empty means none
        ST[_k] = "" if ST[_k] is None else str(ST[_k])
    for _k in ("sourcesink_column", "env_column"):
        if not ST[_k]:
            raise WorkflowError("Config key source_tracking: %s must name a column of the mapping file." % _k)
    if re.search(r"[/{}]", ST["compare_by"]):
        raise WorkflowError("Config key source_tracking: compare_by '%s' is used in a file name and must not contain / { or }." % ST["compare_by"])
ST_RUNS = list(range(1, ST["runs"] + 1)) if ST_ENGINES else []
ST_COMPARE = {"compare": report("data/source_tracking/{sample}/{engine}_by_%s.tsv" % ST["compare_by"],
              caption="../report/source_tracking.rst",
              category="Source tracking",
              subcategory="{engine}",
              labels={
                      "Description": "Sink shares compared by %s (Wilcoxon or Kruskal-Wallis, BH-adjusted)" % ST["compare_by"],
                      "Data type": "Text file",
                      "Engine": "{engine}"})} if ST_ENGINES and ST["compare_by"] else {}
# The design job checks the column of compare_by, so that a wrong name stops the run before the engines start. It gets the
# name in the text of its command and not as a param: after a change of a param, Snakemake would run the design again, and
# with it every FEAST and SourceTracker2 job.
ST_CHECK_COMPARE = "-c %s " % shlex.quote(ST["compare_by"]) if ST_ENGINES and ST["compare_by"] else ""

rule source_tracking_design: # Checks the source, sink, environment, id and compare_by columns once; the design is read by every engine
   conda:
      "../../workflow/envs/feast.yaml"
   wildcard_constraints:
      sample="[^/]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      map="data/{sample}.txt"
   output:
      "data/source_tracking/{sample}/design.tsv"
   params:
      sourcesink=ST["sourcesink_column"],
      env=ST["env_column"],
      id="-d %s" % shlex.quote(ST["id_column"]) if ST["id_column"] else ""  # left out when empty: {x:q} leaves "" unquoted
   log:
      "data/logs/source_tracking–{sample}–design.txt"
   message: "Source tracking: checking the source and sink samples of {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/source_tracking_design.R -i {input.tsv} -m {input.map} -s {params.sourcesink:q} -e {params.env:q} {params.id} " + ST_CHECK_COMPARE + "-o {output} > {log} 2>&1"

rule source_tracking_feast_: # FEAST: one seeded run (seed = run) of the sinks (sink) or of the leave-one-out check (loo)
   conda:
      "../../workflow/envs/feast.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="sink|loo",
      run="[0-9]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      design="data/source_tracking/{sample}/design.tsv"
   output:
      "data/source_tracking/{sample}/runs/feast–{analysis}–{run}.tsv"
   log:
      "data/logs/source_tracking–{sample}–feast–{analysis}–{run}.txt"
   message: "Source tracking: FEAST {wildcards.analysis} run {wildcards.run} for {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/source_tracking_feast.R -i {input.tsv} -g {input.design} -a {wildcards.analysis} -n {wildcards.run} -o {output} > {log} 2>&1"

rule source_tracking_sourcetracker2_: # SourceTracker2: one seeded run (seed = run) of the sinks (sink) or of the leave-one-out check (loo)
   conda:
      "../../workflow/envs/sourcetracker2.yaml"
   wildcard_constraints:
      sample="[^/]+",
      analysis="sink|loo",
      run="[0-9]+"
   input:
      tsv="data/tsv/{sample}.tsv",
      design="data/source_tracking/{sample}/design.tsv"
   output:
      "data/source_tracking/{sample}/runs/sourcetracker2–{analysis}–{run}.tsv"
   params:
      depth=ST["rarefaction_depth"]
   log:
      "data/logs/source_tracking–{sample}–sourcetracker2–{analysis}–{run}.txt"
   message: "Source tracking: SourceTracker2 {wildcards.analysis} run {wildcards.run} for {wildcards.sample}"
   shell:
      "bash ./workflow/scripts/source_tracking_st2.sh -i {input.tsv} -g {input.design} -a {wildcards.analysis} -n {wildcards.run} -r {params.depth} -o {output} > {log} 2>&1"

rule source_tracking_summary_: # Mean and SD over runs, leave-one-out table, stacked bar and heatmap, compare_by tests, summary text
   conda:
      "../../workflow/envs/feast.yaml"
   wildcard_constraints:
      sample="[^/]+",
      engine="feast|sourcetracker2"
   input:
      runs=lambda w: expand("data/source_tracking/{sample}/runs/{engine}–{analysis}–{run}.tsv",
                            sample=w.sample, engine=w.engine, analysis=("sink", "loo"), run=ST_RUNS),
      design="data/source_tracking/{sample}/design.tsv",
      map="data/{sample}.txt"
   output:
      proportions=report("data/source_tracking/{sample}/{engine}_proportions.tsv",
      caption="../report/source_tracking.rst",
      category="Source tracking",
      subcategory="{engine}",
      labels={
              "Description": "Share of each source environment and Unknown per sink (mean and SD over runs)",
              "Data type": "Text file",
              "Engine": "{engine}"}),
      loo=report("data/source_tracking/{sample}/{engine}_loo.tsv",
      caption="../report/source_tracking.rst",
      category="Source tracking",
      subcategory="{engine}",
      labels={
              "Description": "Leave-one-out: share each source sample gets back from its own environment",
              "Data type": "Text file",
              "Engine": "{engine}"}),
      summary=report("data/source_tracking/{sample}/{engine}_summary.txt",
      caption="../report/source_tracking.rst",
      category="Source tracking",
      subcategory="{engine}",
      labels={
              "Description": "Summary",
              "Data type": "Text file",
              "Engine": "{engine}"}),
      stacked=report("data/plots/source_tracking_{sample}/{engine}_stacked.svg",
      caption="../report/source_tracking.rst",
      category="Source tracking",
      subcategory="{engine}",
      labels={
              "Description": "Stacked bars of the source shares per sink",
              "Data type": "Plot - SVG",
              "Engine": "{engine}"}),
      heatmap=report("data/plots/source_tracking_{sample}/{engine}_heatmap.svg",
      caption="../report/source_tracking.rst",
      category="Source tracking",
      subcategory="{engine}",
      labels={
              "Description": "Heatmap of the source shares per sink",
              "Data type": "Plot - SVG",
              "Engine": "{engine}"}),
      **ST_COMPARE
   params:
      compare=lambda w, output: "-c %s -k %s" % (shlex.quote(ST["compare_by"]), shlex.quote(output.compare)) if ST["compare_by"] else "",
      depth=ST["rarefaction_depth"],
      width=config["width"][0],
      height=config["height"][0]
   log:
      "data/logs/source_tracking–{sample}–{engine}–summary.txt"
   message: "Source tracking: summarising the {wildcards.engine} runs for {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/source_tracking_summary.R -e {wildcards.engine} -g {input.design} -m {input.map} -r {params.depth} "
      "-p {output.proportions} -l {output.loo} -s {output.summary} -b {output.stacked} -t {output.heatmap} {params.compare} -x {params.width} -y {params.height} {input.runs} > {log} 2>&1"

rule source_tracking:
   input:
      expand("data/source_tracking/{sample}/{engine}_{table}", sample=config["mysample"], engine=ST_ENGINES,
             table=["proportions.tsv", "loo.tsv", "summary.txt"] + (["by_%s.tsv" % ST["compare_by"]] if ST_ENGINES and ST["compare_by"] else [])),
      expand("data/plots/source_tracking_{sample}/{engine}_{plot}.svg", sample=config["mysample"], engine=ST_ENGINES, plot=["stacked", "heatmap"])
