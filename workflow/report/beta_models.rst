Multi-variable PERMANOVA (adonis2) or constrained ordination (dbRDA, RDA or CCA) of the {{ snakemake.wildcards.dist }} data for the model "{{ snakemake.wildcards.model }}" in {{ snakemake.wildcards.sample }}. The model formula, the way the terms were tested (terms, margin, onedf or none), the restricted-permutation blocks and the number of samples used are written at the top of the file; samples with a missing value in any variable of the model were left out.

Null hypothesis: the variable does not explain any of the variation in the dissimilarities (or in the community composition) after the other variables in the model are accounted for (by margin) or accounted for in the order given (by terms).

If blocks were given, permutations were restricted within blocks. A variable that does not vary within the blocks (for example a subject-level variable when the blocks are subjects) cannot be tested that way: its p-value is reported as NA with a warning.

For the ordinations, anova tables by terms, margin and axis are followed by the adjusted R2, and the triplot shows the samples coloured by the first variable of the formula, the constraints as red arrows and, for RDA and CCA, the ten taxa with the longest arrows. CCA uses chi-square distances on counts and is not designed for compositional data; interpret it with caution and compare it with the CLR-based RDA.
