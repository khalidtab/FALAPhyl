rule alpha_div_calc: # Provides per sample alpha calculation
   conda:
      "../../workflow/envs/phyloseq_vegan_tidyverse.yaml"
   input:
      "data/tsv/{sample}.tsv"
   output:
      alphadiv=report("data/alpha_div/calc_{sample}–{alpha}.txt",
      caption="../report/alpha_calc.rst",
      category="Alpha diversity",
      subcategory="{alpha}",
      labels={
              "Description": "Calculations of alpha diversity",
              "Data type": "Text file",
              "Method": "{alpha}"
              })
   params:
      samples=lambda w: mapping_key(w.sample, [])   # see filter_biom
   message: "Alpha diversity - {wildcards.alpha}: Calculating alpha diversity for {wildcards.sample}"
   shell:
      "Rscript --vanilla ./workflow/scripts/alpha_generate.R -i {input} -o {output.alphadiv} -a {wildcards.alpha} "


rule alpha_div_plot: # Calculates alpha diversity in each group, and outputs a PDF plot, and calculates the alpha diversity statistical analysis using nonparametric methods
   conda:
      "../../workflow/envs/ggpubr.yaml"
   input:
      map="data/{sample}.txt",
      alphadiv="data/alpha_div/calc_{sample}–{alpha}.txt"
   output:
      svg=report("data/plots/alpha_div_{sample}/{group}–{alpha}.svg",
      caption="../report/alpha_plot.rst",
      category="Alpha diversity",
      subcategory="{alpha}",
      labels={
              "Description": "Violin plot with statistically significant calculations",
              "Data type": "Plot - SVG",
              "Method": "{alpha}",
              "Grouping category": "{group}"
              })
   params: 
      color=config["color"][0],
      width=config["width"][0],
      height=config["height"][0]
   message: "Alpha diversity - {wildcards.alpha}: Plotting variable {wildcards.group} for {wildcards.sample}"
   shell:
      "mkdir -p tmp data/plots/alpha_div_{wildcards.sample} &&"
      "Rscript --vanilla ./workflow/scripts/alpha_plot.R -i {input.alphadiv} -m {input.map} -c {wildcards.group}{params.color} -g {wildcards.group} -o {output.svg} -x {params.width} -y {params.height} "


rule alpha_div_stats: # Provides per sample alpha calculation
   conda:
      "../../workflow/envs/ggrepel.yaml"
   input:
      "data/alpha_div/calc_{sample}–{alpha}.txt"
   output:
      alphadiv=report("data/alpha_div/stats_{sample}–{group}–{alpha}.txt",
      caption="../report/alpha_stats.rst",
      category="Alpha diversity",
      subcategory="{alpha}",
      labels={
              "Description": "Nonparametric statistical testing",
              "Data type": "Text file",
              "Method": "{alpha}",
              "Grouping category": "{group}"
              })
   params:
      mapping=lambda w: mapping_key(w.sample, [w.group])   # mapping_file.py
   log:
      "data/logs/alpha_stats–{sample}–{group}–{alpha}.txt"
   message: "Alpha diversity - {wildcards.alpha}: Performing non-parametric testing on  {wildcards.sample}'s variable {wildcards.group}"
   shell:
      "Rscript --vanilla ./workflow/scripts/alpha_div_nonparam.R -i data/alpha_div/calc_{wildcards.sample}–{wildcards.alpha}.txt -o {output.alphadiv} -m data/{wildcards.sample}.txt -g {wildcards.group} > {log:q} 2>&1"


rule alpha_div: # Final step in alpha diversity calculations, to clean up temporary files
   input:
      svg="data/plots/alpha_div_{sample}/{group}–{alpha}.svg",
      stats="data/alpha_div/stats_{sample}–{group}–{alpha}.txt"
   output:
      temporary(touch("tmp/expand–{sample}–{alpha}–{group}.txt"))   # temporary(): see rule betapart (betapart.smk)
   message: "Alpha diversity: Cleaning up…"
   shell:
      "find data/plots/alpha_* -empty -type d -delete &&"
      "find data/alpha_div/ -empty -type d -delete "


rule alpha:
  input:
   expand("tmp/expand–{sample}–{alpha}–{group}.txt", sample=config["mysample"], alpha=config["alpha"], group=config["group"])
