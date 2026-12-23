Quality control of {{ snakemake.wildcards.sample }}: how deeply each sample was sequenced, and what the filters of the differential abundance analysis keep. These files describe the feature table; they do not change it.

The depth summary lists for each sample the reads, the number of features observed, and Good's coverage (1 - singletons / reads). The histogram shows the reads per sample. The rarefaction curves show how many features one would expect with fewer reads. Both plots have one panel for each group column, coloured by its values.

A curve that still rises at its end means that more reads would have shown more features. The reverse is not true for a table without singletons, such as one from DADA2: its curves are always flat at the end and its coverage is always 1, however few reads there are.

The filter table has one row for each combination of DA_minabund, DA_minread and DA_minsample: the features kept, the features summed into "Others", and the percentage of the reads that stays in individual features. It is made from the whole table. The differential abundance analysis filters the samples of each comparison separately, so its numbers can differ, above all when DA_minsample is near the number of samples in a comparison.
