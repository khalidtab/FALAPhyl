Association networks of {{ snakemake.wildcards.sample }} for the levels of {{ snakemake.wildcards.group }} (NetCoMi; Peschel et al., Briefings in Bioinformatics 2021), made with the method "{{ snakemake.params.method }}". The nodes are the {{ snakemake.params.top }} most abundant features over all samples with a value in {{ snakemake.wildcards.group }}, so every level has the same nodes. An edge connects two features whose abundances go up and down together, or in opposite directions, across the samples of the level. It does not show that the two organisms interact.

The edge table lists the edges of the network of one level: the association, and the dissimilarity and adjacency (edge weight) that NetCoMi derives from it. When the table is empty, the log says why: too few samples, no reliable network, or no edges.

The comparison file puts the networks of two levels side by side: the global network measures, the Jaccard index of the most central nodes and of the putative hubs, the adjusted Rand index of the clusters, and the nodes whose centralities differ most. The differences have p-values only when netcomi: permutations is above 0; the top of the file says how the labels were permuted.

Putative hubs are the nodes whose eigenvector centrality is above the 95% quantile of their network. This is a statistical label, not evidence that a taxon is a keystone.

The plot shows the two networks in the same layout. The colour of a node is its cluster and its size is the abundance of the feature. Putative hubs have a black border and a bold label.
