rule all:
   input: "{sample}.final"
   shell: "touch {input}"

rule biom:
   conda:
      "./workflow/envs/biom.yaml"
   message: "Creating biom"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}biom"))
   shell:
      "touch {output}"

rule DAtest:
   conda:
      "./workflow/envs/DAtest.yaml"
   message: "Creating DAtest"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}datest"))
   shell:
      "touch {output}"

rule ancombc2:
   conda:
      "./workflow/envs/ancombc2.yaml"
   message: "Creating ancombc2"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}ancombc2"))
   shell:
      "touch {output}"

rule csvkit:
   conda:
      "./workflow/envs/csvkit.yaml"
   message: "Creating csvkit"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}csvkit"))
   shell:
      "touch {output}"

rule fastspar:
   conda:
      "./workflow/envs/fastspar.yaml"
   message: "Creating fastspar"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}fastspar"))
   shell:
      "touch {output}"


rule ggpubr:
   conda:
      "./workflow/envs/ggpubr.yaml"
   message: "Creating ggpubr"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}ggpubr"))
   shell:
      "touch {output}"


rule ggrepel:
   conda:
      "./workflow/envs/ggrepel.yaml"
   message: "Creating ggrepel"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}ggrepel"))
   shell:
      "touch {output}"


rule phyloseq:
   conda:
      "./workflow/envs/phyloseq_vegan_tidyverse.yaml"
   message: "Creating phyloseq"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}phyloseq"))
   shell:
      "touch {output}"

rule dunn:
   conda:
      "./workflow/envs/dunn.yaml"
   message: "Creating Dunn"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}dunn"))
   shell:
      "touch {output}"

      
rule composition:
   conda:
      "./workflow/envs/composition.yaml"
   message: "Creating composition"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}composition"))
   shell:
      "touch {output}"

rule lmm:
   conda:
      "./workflow/envs/lmm.yaml"
   message: "Creating lmm"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}lmm"))
   shell:
      "touch {output}"

rule mmuphin:
   conda:
      "./workflow/envs/mmuphin.yaml"
   message: "Creating mmuphin"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}mmuphin"))
   shell:
      "touch {output}"

rule decontam:
   conda:
      "./workflow/envs/decontam.yaml"
   message: "Creating decontam"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}decontam"))
   shell:
      "touch {output}"

rule maaslin3:
   conda:
      "./workflow/envs/maaslin3.yaml"
   message: "Creating maaslin3"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}maaslin3"))
   shell:
      "touch {output}"

rule siamcat:
   conda:
      "./workflow/envs/siamcat.yaml"
   message: "Creating SIAMCAT"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}siamcat"))
   shell:
      "touch {output}"

rule feast:
   conda:
      "./workflow/envs/feast.yaml"
   message: "Creating FEAST"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}feast"))
   shell:
      "touch {output}"

rule sourcetracker2:
   conda:
      "./workflow/envs/sourcetracker2.yaml"
   message: "Creating SourceTracker2"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}sourcetracker2"))
   shell:
      "touch {output}"

rule netcomi:
   conda:
      "./workflow/envs/netcomi.yaml"
   message: "Creating NetCoMi"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}netcomi"))
   shell:
      "touch {output}"

rule vegan:
   conda:
      "./workflow/envs/vegan.yaml"
   message: "Creating vegan"
   input:
      "{sample}"
   output:
      temporary(touch("{sample}vegan"))
   shell:
      "touch {output}"

rule results:
   version: "1.0"
   input:
      rules.biom.output,
      rules.composition.output,
      rules.lmm.output,
      rules.mmuphin.output,
      rules.decontam.output,
      rules.maaslin3.output,
      rules.siamcat.output,
      rules.feast.output,
      rules.sourcetracker2.output,
      rules.netcomi.output,
      rules.vegan.output,
      rules.csvkit.output,
      rules.fastspar.output,
      rules.ggpubr.output,
      rules.ggrepel.output,
      rules.dunn.output,
      rules.DAtest.output,
      rules.ancombc2.output,
      rules.phyloseq.output
   message: "Cleaning up…"
   output:
      "{sample}.final"
   shell:
      "echo Done building environments"