Contaminants in {{ snakemake.wildcards.sample }}, scored by the R package decontam (Davis et al., Microbiome 2018) with the method "{{ snakemake.params.method }}". The table has one row for each feature, with the lowest scores (p) first. A feature with p below {{ snakemake.params.threshold }} is called a contaminant.

- prevalence: is the feature found more often in the negative controls than in the true samples?
- frequency: does the share of the feature fall when the DNA concentration of the sample rises?
- combined: both scores in one (Fisher's method).

The columns prev_neg and prev_pos give the number of negative controls and of true samples that have the feature; prev_neg is empty (NA) without a column for the negative controls. The cleaned table and its mapping file leave out the contaminants, the negative controls, and the features and samples without any reads left.

The score is a statistical call, not a proof. Look at the features near the threshold, and at the abundant ones that were called contaminants, before you use the cleaned table.
