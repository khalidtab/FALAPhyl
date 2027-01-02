ZiPi plot based on the SparCC network of {{ snakemake.wildcards.groupcategory }} category, part of the group {{ snakemake.wildcards.group }}. Modularity is based on Louvain algorithm of only the positive, undirected edges.

The features on or above the green line (Zi of 2.5), or on or to the right of the orange line (Pi of 0.62), have a label: the last two ranks of their name, or more where another feature has the same two. In a crowded plot, some labels are left out; the whole names and all values are in the nodes file.

Other parameters are as follows:

- Core level: {{ snakemake.config["threshold"] }}
- P-value cut off to consider: p < {{ snakemake.config["sparcc_pvalue"] }}
- Correlation cut off level: {{ snakemake.config["sparcc_corr"] }}

