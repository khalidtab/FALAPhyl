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

## Composition

`composition` draws the taxonomic composition of the samples for every variable listed under `group`, and finds the core microbiome of each level of that variable. It is not part of the default run: it runs whenever you ask for its target, with the settings of the `composition` block in `falaphyl.yaml`, so it has no on/off switch:

> snakemake composition --cores all --use-conda

A `falaphyl.yaml` written before this module has no `composition` block. The target then does nothing and says so; copy the block from the shipped `data/falaphyl.yaml` to run it. A setting the block does not know (a misspelt key, or `enabled`) stops the run with a message naming it.

Settings (`composition` block of `falaphyl.yaml`):

- `top_n` (default 15, from 1 to 16): the taxa shown in the stacked bars and the heatmap, chosen by their mean relative abundance. The other taxa are summed into "Other". The limit of 16 is the number of colours the stacked bars can keep apart.
- `taxonomic_level` (default `genus`): `feature`, `phylum`, `class`, `order`, `family` or `genus`. The names are read from feature IDs written as `k__...; p__...; c__...; o__...; f__...; g__...` (`;` or `|` between ranks). A feature whose ID has no such string, or has no name at that level (for example an empty `g__`), is counted as "Unassigned". At `feature` level the feature IDs are used as they are. If no feature ID has a taxonomy string at all, the feature IDs are used instead and the log says so. Taxonomy kept only in the biom file's metadata is not read. The counts are summed per taxon before the top taxa are picked.
- Taxa are told apart by their lineage, not by their name alone. A taxon is its lineage of named ranks from the top down to the chosen level, as in QIIME 2's `taxa collapse` (ranks with no name, such as an empty `f__`, are skipped). Taxa that share a name in different lineages therefore stay separate, for example SILVA's `g__uncultured` under many families. Such a name is shown with its parent rank, for example `uncultured (f__Lachnospiraceae)`. If the parents share a name as well, the next rank up is added, for example `uncultured (o__Oscillospirales; f__uncultured)`. A taxon named like the "Other" or "Unassigned" bins also gets its parent rank. The log lists the shared names. Features with the same lineage are summed even if their IDs differ in spacing or separators.
- `core_prevalence` (default 0.8) and `core_detection` (default 0.001): a taxon is core in a level when its relative abundance is above `core_detection` (0.001 = 0.1%) in at least `core_prevalence` (0.8 = 80%) of that level's samples.

Outputs, per sample file and `group` variable:

- `data/plots/composition_{sample}/stacked–{group}.svg`: stacked bars of every sample, one panel per level; within a panel the samples are ordered by the share of the most abundant named taxon.
- `data/plots/composition_{sample}/stacked_mean–{group}.svg`: stacked bars of the mean of each level.
- `data/plots/composition_{sample}/heatmap–{group}.svg`: relative abundance (%) of the top taxa on a log colour scale, with the samples clustered within each level.
- `data/composition/{sample}/core–{group}.tsv`: the core taxa of each level, with columns `group`, `taxon`, `prevalence`, `mean_relative_abundance` and `n_samples`.
- `data/plots/composition_{sample}/upset_core–{group}.svg`: an UpSet plot of the core taxa shared between levels. If no level has a core taxon, the plot says so.
- `data/composition/{sample}/stacked–{group}.tsv`: the data behind the stacked bars, with columns `sample`, `group`, `taxon` and `relative_abundance` (a fraction of the sample's reads).

Caveats: samples with no value for the group variable are left out, and the log (`data/logs/composition–{sample}–{group}.txt`) says how many. "Unassigned" is treated like a taxon, so it can be among the top taxa and in the core. With few samples in a level, prevalence moves in large steps: one sample is 100% or 0%.

## Mixed-model alpha diversity

`alpha_lmm` models each alpha diversity metric listed under `alpha` (the per-sample values in `data/alpha_div/calc_{sample}–{alpha}.txt`, computed as for the `alpha` target) against several variables at once. With a random-effect column it fits a linear mixed model with a random intercept (`lmerTest::lmer`, REML), which suits repeated measures such as several visits or sites per subject. Without one it fits an ordinary linear model (`lm`).

Enable it by listing models under `alpha_models` in `falaphyl.yaml` (an empty list, the default, turns it off):

```yaml
alpha_models:
     - name: main
       formula: "condition + age"   # right-hand side; columns of the mapping file
       random: "subject_ID"         # "" fits lm instead of lmer
```

Run it with `snakemake alpha_lmm --cores all --use-conda`. Each metric and model gives `data/alpha_div/models/{sample}/{alpha}–{model}.txt`, which contains:
- the Type III ANOVA (F tests with Satterthwaite's denominator degrees of freedom for mixed models);
- the fixed-effect coefficients with 95% confidence intervals;
- Tukey-adjusted pairwise contrasts (`emmeans`) between the levels of each factor in the formula;
- the random-effect and residual variances;
- a Shapiro-Wilk test of the residuals.

Caveats:
- Observed and Chao1 are modelled on `log1p` (log(1 + x)), and the output says so. Their estimates and contrasts are on that scale.
- Text and TRUE/FALSE columns are treated as factors (the first level alphabetically is the reference), and so are columns written as `factor(x)` in the formula. Other numeric columns are covariates.
- Numeric covariates are centred at their mean before fitting, and the header says so with the means. The intercept and the main effects of terms that interact with a covariate (e.g. `condition` in `condition * age`) are then estimated and tested at the mean covariate value, where the pairwise contrasts are, not at 0 (age 0 would be far outside the data). Slopes and interaction tests do not change. A covariate used inside an expression, such as `log(age)`, is not centred. If it is part of an interaction, the header gets a WARNING; write `scale(log(age), scale = FALSE)` to centre it.
- A model the data cannot support stops with a message that names the column and the config key. This happens when a factor has only one level among the samples used, a covariate has the same value everywhere, or a column has no values. It also happens when the random-effect column has one level, or a different value for every sample (one sample per subject: use `random: ""`).
- Model names may contain only letters, digits, `_`, `.` and `-`, because they become part of file names.
- Samples with a missing value in any column of the model are left out, and so are samples with a non-finite alpha value (e.g. the InvSimpson of an empty sample). The header gives the number used and the number dropped.
- Notes from the fit are written under the header. A "boundary (singular) fit" note means the random-effect variance was estimated as 0, so the model is effectively an `lm`.
- A small Shapiro-Wilk p-value means the residuals are not normal. The non-parametric tests of the `alpha` target are then the safer reading.
