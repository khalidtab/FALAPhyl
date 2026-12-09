![image](FALAPhyl.png)

# FALAPhyl: *F*orays into *A*utomating *L*aborious *A*nalyses of *Phyl*ogeny

This is a pipeline that fully automates some bioinformatic analysis using well-recognised packages such as PhyloSeq, ggplot and others. It is built on top of snakemake.

The rationale for this is to perform exploratory analysis of your feature data, and produce publication quality plots for beta diversity (Principal Coordinates Analysis - PCoA, Non-metric Multidimensional Scaling - NMDS), alpha diversity, the network connectivity Zi-Pi plot (Zi within-module connectivity, Pi among-module connectivity).

You need a features table in a biom file format, and a mapping file. If compositional beta diversity is specified (PhILR), a rooted tree is not needed as one is automatically generated using Ward Hierarchical clustering. Note that the PhILR script only uses the tree to identify which nodes to compare against other nodes, and not the distances between them.

## Example

If you are using the docker image, you will need to mount the OS's folder as a volume:

> docker run --rm -it -v ~/Path/To/Your/Folder:/data khalidtab/falaphyl:latest start

This will copy the following files to your path (if they are not there already):

- `FALAPhyl_environments.txt`: Contains the paths to the snakemake environments used by the pipeline. It is helpful if you want to run specific commands on the environment yourself.
- `FALAPhyl_metadata.txt`: template file to use
- `falaphyl.yaml`: configuration file

Before executing the code, ensure the following:

1. `filename.biom`, where filename` is the file name that is exactly the same as the other input files (mapping file)
2. Mapping file in the `filname..txt` format, where `filename` is the file name that is exactly the same as the other input files (`biom`). File is in the format typically used for Qiime2. That is, first column "#SampleID", contains sample IDs that match those in the biom file, then the other columns are the additional variables you're interested in analyzing. It might be best if you use the `FALAPhyl_metadata.txt` as your template, then modify it to be the same name as the `biom` file. Save it as `filename.txt`.
3. `falaphyl.yaml`: the file with the input parameters. The `filename` must be listed in there.

To run the pipeline. Run the following command

> snakemake alpha beta breakdown network diff paired_alpha paired_beta paired_diff --cores all --use-conda --keep-going --retries 5 --scheduler greedy --rerun-incomplete

## Command explanations

1. `alpha`: alpha diversity, and violin plots of the graphs
2. `beta`: dissimilarity matrices, ADONIS, ANOSIM, Beta dispersion, PCoA and NMDS
3. `breakdown`: Jaccard and Bray-Curtis broken down to their corresponding components (per the R package Betapart). ANOSIM on the two components. Probability density function of the components through permutation.
4. `network`: nodes and edges based on SparCC. Zi-Pi graphs to determine which nodes are most interesting.
5. `diff`: differential abundance using multiple methods, using the R package DAtest. Will do pairwise comparisons of selected variables. Will output differential abundance, power analysis, and the following graphs to help identify the best method: AUC, FDR, Power, and Scores. Besides the DAtest built-in methods, `DA_tests` accepts methods that FALAPhyl runs inside DAtest's spike-in framework: `abc2` (ANCOM-BC2), `lin` (LinDA), `ma3a` / `ma3p` (MaAsLin3 abundance / prevalence), `zic` (ZicoSeq), `adxs` (ALDEx2 with a scale model) and the Tweedieverse models `CPLM`, `ZICP`, `ZSCP`, `ZACP` (see the method list in `falaphyl.yaml`). `abc` (ANCOM-BC 1) was removed; a config that still lists it stops with "abc was replaced by abc2 (ANCOM-BC2)". In the Method column, "(unpaired fallback)" after a Tweedieverse code (e.g. `CPLM (unpaired fallback)`) means the paired random-effect fit failed and that test ran unpaired; the job log has a WARNING line with the reason. DAtest scores every method, built-in or added, on the same basis: AUC on raw p-values, FDR and Power at BH-adjusted p ≤ 0.1. abc2's sensitivity filter (`passed_ss`) and the other methods' own q-value adjustments apply in the per-comparison `diff` tables, not in the spike-in evaluation. If an added method fails in a spike-in run, that run is dropped with a WARNING in the log; if it fails in every run, the job stops with the method's own error.
6. `paired_alpha`: For paired/repeated measures. Alpha diversity differences but restricted to differences within a subject.
7. `paired_beta`: For paired/repeated measures. Same as the breakdown option above, but the comparison is restricted to differences within the subject.
8. `paired_diff`: For paired/repeated measures. Same as the diff option above, but the comparisons is restricted to differences within the subject.
9. `beta_models`: multi-variable PERMANOVA (`vegan::adonis2`) with a formula such as `condition + age + smoking`, per distance and per model listed under `beta_models` in `falaphyl.yaml` (off while the list is empty). Samples with a missing value in any column of the formula are dropped, and the output says how many. `by` chooses `terms`, `margin`, `onedf` or `none`. With `blocks` (e.g. `subject_ID`) permutations are restricted within blocks; a term that does not vary within the blocks (such as a subject-level variable) gets `NA` and a warning rather than an invalid p-value. Output: `data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt`.
10. `constrained_ordination`: dbRDA (`dbrda`, on each distance), RDA (`rda`, on CLR counts and, when PhILR is a distance, on the PhILR coordinates) and CCA (`cca`, on counts; not designed for compositional data, so it prints a caution) for each `beta_models` formula, switched on with the `constrained_ordination` flags in `falaphyl.yaml`. Output: `anova` by terms, margin and axis plus the adjusted R² in `data/distance/ORDINATION/{sample}/{method}–{dist}–{model}.txt`, and a triplot coloured by the first term of the formula (top 10 taxa arrows for `rda` and `cca`) in `data/plots/ordination_{sample}/`.

Example: `snakemake beta_models constrained_ordination --cores all --use-conda`
