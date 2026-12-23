Source tracking ({{ snakemake.wildcards.engine }}) of {{ snakemake.wildcards.sample }}: the share of each sink sample that resembles each source environment, plus an Unknown share for what none of the sources explains. Values are the mean over repeated seeded runs, with the SD over runs in the _sd columns (NA with one run).

Shared ASVs indicate similarity to a source, not transmission: a sink can resemble a source because both draw on the same wider community, not because one seeded the other.

The leave-one-out table checks that the sources can be told apart: each source sample is classified against the other source samples, and its largest share among the source environments should be its own (n_assigned_back; own_mean is that share, and Unknown what is left unexplained). Environments that fail this are too alike to separate, so their shares in the sinks should not be read on their own. A low own_mean with a high Unknown only means the samples are poorly explained by the other samples of their environment.

FEAST rarefies every sample to COVERAGE, the lowest depth among the source and sink samples, and its Unknown share shrinks as COVERAGE falls; the summary warns, and names the samples, when a few shallow samples hold COVERAGE below a quarter of the median depth. FEAST also needs at least 2 source samples for each sink, because with 1 its Unknown share cannot be estimated.

With compare_by, the sink shares of each source are compared between the groups of that mapping column (Wilcoxon rank-sum for two groups, Kruskal-Wallis for more), with Benjamini-Hochberg adjusted p-values.
