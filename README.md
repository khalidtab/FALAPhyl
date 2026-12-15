![image](FALAPhyl.png)

# FALAPhyl: *F*orays into *A*utomating *L*aborious *A*nalyses of *Phyl*ogeny

This is a pipeline that fully automates some bioinformatic analysis using well-recognised packages such as PhyloSeq, ggplot and others. It is built on top of snakemake.

The rationale for this is to perform exploratory analysis of your feature data, and produce publication quality plots for beta diversity (Principal Coordinates Analysis - PCoA, Non-metric Multidimensional Scaling - NMDS), alpha diversity, the network connectivity Zi-Pi plot (Zi within-module connectivity, Pi among-module connectivity).

You need a features table in a biom file format, and a mapping file. If compositional beta diversity is specified (PhILR), a rooted tree is not needed: no tree is supplied to the PhILR script, so it uses a random tree. This is by design. PhILR is run with uniform weights, so the distances between samples do not depend on the tree: they equal the Aitchison distance (of the counts plus 1). The individual balances (the PhILR coordinates) do depend on the random tree, so they are arbitrary and should not be interpreted.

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

The analysis modules (entries 9 to 19 below) run only when they are switched on in `falaphyl.yaml`, except `qc` and `composition`, which run whenever their targets are requested. To run them:

> snakemake beta_models constrained_ordination composition alpha_lmm batch qc decontam clinical siamcat source_tracking netcomi --use-conda --cores all --keep-going --retries 5 --rerun-incomplete --scheduler greedy

## Command explanations

1. `alpha`: alpha diversity, and violin plots of the graphs
2. `beta`: dissimilarity matrices, ADONIS, ANOSIM, Beta dispersion, PCoA and NMDS
3. `breakdown`: Jaccard and Bray-Curtis broken down to their corresponding components (per the R package Betapart). ANOSIM on the two components. Probability density function of the components through permutation.
4. `network`: nodes and edges based on SparCC. Zi-Pi graphs to determine which nodes are most interesting.
5. `diff`: differential abundance using multiple methods, using the R package DAtest. Will do pairwise comparisons of selected variables. Will output differential abundance, power analysis, and the following graphs to help identify the best method: AUC, FDR, Power, and Scores. Besides the DAtest built-in methods, `DA_tests` accepts methods that FALAPhyl runs inside DAtest's spike-in framework: `abc2` (ANCOM-BC2), `lin` (LinDA), `ma3a` / `ma3p` (MaAsLin3 abundance / prevalence), `zic` (ZicoSeq), `adxs` (ALDEx2 with a scale model) and the Tweedieverse models `CPLM`, `ZICP`, `ZSCP`, `ZACP` (see the method list in `falaphyl.yaml`). `abc` (ANCOM-BC 1) was removed; a config that still lists it stops with "abc was replaced by abc2 (ANCOM-BC2)". DAtest scores every method from its spike-in runs: AUC on raw p-values, FPR as the share of non-spiked features with raw p ≤ 0.05, and FDR and Power at adjusted p ≤ 0.1. Built-in methods use their own adjustment (BH for most of them); DAtest re-adjusts the added methods' raw p-values with BH, so abc2's sensitivity filter (`passed_ss`) and the methods' own q-values apply in the per-comparison `diff` tables, not in this evaluation. If an added method fails in a spike-in run, that run is dropped with a WARNING in the log; if it fails in every run, the job stops with the method's own error. `adx` (ALDEx2) appears twice in the AUC, FDR, Power and Scores tables and plots because DAtest (2.8.0) scores its t-test and its Wilcoxon test as two methods, `ALDEx2 t-test (adx)` and `ALDEx2 wilcox (adx)`.
6. `paired_alpha`: For paired/repeated measures. Alpha diversity differences but restricted to differences within a subject.
7. `paired_beta`: For paired/repeated measures. Same as the breakdown option above, but the comparison is restricted to differences within the subject.
8. `paired_diff`: differential abundance within subjects, for repeated measures such as visits of the same patients. As in `diff`, DAtest ranks the methods listed under `paired_DA_tests` with spike-ins, but here the group labels are shuffled only within each subject (the `subjectID` column), and each method tests the real data with the subject taken into account. In each pairwise comparison, only the subjects with samples in both groups are used, by every method and in both steps; the others are left out and named in the log. A subject's samples in the same group (for example several sites sampled at one visit) are summed into one sample, so every method gets one sample per subject in each group: kept apart, they would count as independent evidence for the group difference, and the p-values would come out too small. For the same reason, do not set `subjectID` to a column that names each site: the sites of one subject would be treated as independent subjects (pseudo-replication). A comparison in which fewer than 2 subjects have samples in both groups is not analysed (`diff` compares such groups between subjects), nor is one that holds samples with no value in the `group` column; a `group` with no comparison left stops `paired_diff` with that reason.

   Before any DA job, `paired_diff` writes `data/diffpaired/<sample>–<group>–minAbd…minR…minS…/paired_design.txt` (also shown on screen and in `data/logs/pairedDesign–….txt`): for each comparison, how many samples and subjects it uses, which it leaves out or sums, and which methods will stop and why. To read it before the long run, run `snakemake paired_diff_design --use-conda --cores 1`, which runs no DA method.

   Not every method fits every design. A method that cannot run stops at the start of its job, and its log says why and what to do:
   - DAtest's mixed models (`lli`, `lli2`, `vli`, `neb`, `poi`, `zig`, `lia`, `lic`) need at least 5 subjects with samples in both groups. FALAPhyl's `abc2`, `lin`, `ma3a`, `ma3p` and the Tweedieverse models run with fewer, with a WARNING in the log.
   - `adx`, `bay`, `ere`, `ere2`, `msf`, `qpo`, `znb` and `zpo` have no paired version (they can stay in `DA_tests`). The multi-group codes, the correlation codes, the codes that DAtest's spike-in leaves out with two groups, and `mva` (its R package is not in FALAPhyl's DAtest environment) cannot be used either.

   The jobs of the other methods still run (with `--keep-going`), but the plots and the Dunn test of a `group` need every listed method: fix `paired_DA_tests` and run `paired_diff` again to get them.

   With fewer than 5 subjects in both groups, `paired_design.txt` and every job log also have a WARNING about the spike-in itself: shuffling the labels within so few subjects gives back the real labels, or the two groups swapped, in 1 of every 2^(n-1) runs on average (1 in 8 with 4 subjects), and if the groups really differ, those runs make every method's FPR and FDR read higher, and its AUC lower, than they should.

   With 5 pairs or fewer, the exact Wilcoxon signed-rank test (`wil`) cannot give a p-value below 2/2^n (0.0625 with 5 pairs, 0.125 with 4), so `wil` may find little or nothing whatever the data, and the log has a WARNING. With tied or zero differences R uses a normal approximation instead, whose smallest p-value differs (with 5 pairs: 0.037 when every difference has the same size, 0.1 with one zero difference).

   In `paired_DA_tests`, `ttt`, `ltt`, `ltt2`, `ttr`, `tta` and `ttc` are paired t-tests and `wil` is the Wilcoxon signed-rank test: DAtest's paired versions. R 4.4 broke them (they gave no p-values); FALAPhyl repairs them, with the results DAtest 2.8.0 gave on R 4.1.3, and each of their jobs first checks the repair on a small known example. FALAPhyl fits `CPLM`, `ZICP`, `ZSCP` and `ZACP` with the subject as random effect itself (glmmTMB, with the Tweedie power held between 1.01 and 1.99), because Tweedieverse's own paired fit fails. In the Method column, "(unpaired fallback)" after one of them (e.g. `CPLM (unpaired fallback)`) means that fit failed and the method ran unpaired; the job log has a WARNING line with the reason. Their job logs may also have glmmTMB's warning "package version mismatch" (glmmTMB was built with TMB 1.9.19, and the environment has TMB 1.9.23), which asks to re-install glmmTMB. It is expected, and nothing needs re-installing: it comes from the package versions of FALAPhyl's DAtest environment, and these fits were checked to give the same results with other glmmTMB and TMB versions.

   The paired spike-in gives higher FPR and FDR than `diff`'s on data with a strong real group difference, for every method, so compare methods within `paired_diff`, not across the two targets.

   Paired methods take longer than unpaired ones. In rough timings on the 40-sample A vs B comparison of the test data, on a busy machine, `neb` took about 100 times as long as unpaired (one paired `neb` job at 20 runs took about 13 minutes), `lin` about 20 times and `poi` about 8 times; `lli`, `vli` and `ds2` took about as long, and the paired `CPLM` fit costs about as much CPU time as the unpaired one. `paired_diff` runs one spike-in job per method, effect size (`DA_effectSize`) and comparison, and one real-data job per method and comparison. To save time, list fewer methods or effect sizes, run `paired_diff` on its own, or lower `paired_DA_runs` for a first look (for example `--config paired_DA_runs=5`). Keep 20 for results you report: fewer runs make the ranking noisier, and a different number of runs redraws every run (5 runs are not the first 5 of 20).
9. `beta_models`: multi-variable PERMANOVA (`vegan::adonis2`) with a formula such as `condition + age + smoking`, per distance and per model listed under `beta_models` in `falaphyl.yaml` (off while the list is empty). Samples with a missing value in any column of the formula are dropped, and the output says how many. `by` chooses `terms`, `margin`, `onedf` or `none`. The permutations follow the model's `blocks`, a mapping column of subjects such as `subject_ID`; with `blocks` empty or left out, the top-level `beta_blocks` is used if it is set, and `blocks: none` asks for free permutations. With blocks, the header of the output file says how each term is tested, with the number of permutations used: a term that varies within subjects (such as the visit or the site) is permuted within subjects; a subject-level term (the same for every sample of a subject, such as smoking) is tested by relabelling whole subjects, which is exact when that variable was assigned to the subjects at random and approximate when it is related to the other terms; interactions have no exact permutation test and are marked as approximate, and the p-value of an interaction of a subject-level variable with one that varies within subjects can come out too small when that variable also differs between subjects (as a measurement such as probing depth usually does). A subject-level term that shares a variable with an interaction with a term that varies within subjects gets `NA`, with a warning, because relabelling it would scramble that interaction too: `arm` in `arm * visit` by `terms` or `onedf` (by `margin`, vegan does not test a term that an interaction contains), and `arm:sex` next to `arm:visit` under any `by`. A term that permutations cannot test gets `NA`, with a warning, too: one that is the same for every sample of a subject although its variables are not (such as `I(depth > 4)` when each subject's samples all lie on the same side of 4), and one that holds the subject-level effect of a variable that is not a term of its own (`arm:visit` or `arm:depth` without `arm`, or `interaction(arm, visit)`; by `terms` or `onedf`, also when `arm` comes after it in the formula). So does a term with a part that is constant within every subject only because of how the samples fall into the subjects, with no term missing: `smoking:visit` in `smoking * visit` when the only smoker with samples at one visit has none at the others, or `visit` when one of its levels comes only from subjects with one sample; the warning names those levels and subjects. With `by: none`, the overall test of a model with both kinds of terms uses permutations within subjects, so it tests only the terms that vary within subjects, given the subject-level ones; the output says so. The last column, `Permutation`, names the scheme behind each p-value: `free`, `within`, `whole`, or `none` when there is no p-value. With neither `blocks` nor `beta_blocks` set, the permutations are free, and the output warns when the column named by `subjectID` has subjects with several samples and the model has subject-level terms, whose p-values are then likely to come out too small. A sample with no value in the blocks column stops the job, naming the sample. Output: `data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt`.
10. `constrained_ordination`: dbRDA (`dbrda`, on each distance), RDA (`rda`, on CLR counts and, when PhILR is a distance, on the PhILR coordinates) and CCA (`cca`, on counts; not designed for compositional data, so it prints a caution) for each `beta_models` formula, switched on with the `constrained_ordination` flags in `falaphyl.yaml`. Its permutation tests follow the model's blocks as in entry 9, with the same `Permutation` column; with blocks and a subject-level term in the model (or a term that holds a subject-level effect, as in entry 9), the p-values by axis are `NA`, with a warning, as every axis mixes the terms. Output: `anova` overall, by terms, margin and axis plus the adjusted R² in `data/distance/ORDINATION/{sample}/{method}–{dist}–{model}.txt`, and a triplot coloured by the first term of the formula in `data/plots/ordination_{sample}/`, with the constraints as arrows and, for `rda` on CLR counts and for `cca`, the 10 taxa with the longest arrows. While the PhILR tree is the random one described above, the triplot of `rda` on the PhILR coordinates has no balance arrows, as single balances of a random tree mean nothing. With the uniform weights used here, its tests and R² equal those of `rda` on CLR counts with a pseudocount of 1, and so do its sample scores up to the sign of each axis, because the tree only rotates the coordinates.

Example: `snakemake beta_models constrained_ordination --cores all --use-conda`

11. `composition`: stacked bars and a heatmap of the most abundant taxa, the core microbiome of each level of each `group` variable, and an UpSet plot of the core taxa shared between levels. It has no on/off switch: it runs whenever its target is requested, with the settings of the `composition` block. See [Composition](#composition).
12. `alpha_lmm`: linear mixed models (or ordinary linear models) of each alpha diversity metric against several variables at once, with an optional random intercept for repeated measures. Off until models are listed under `alpha_models`. See [Mixed-model alpha diversity](#mixed-model-alpha-diversity).
13. `batch`: checks whether a batch column (sequencing run, plate, ...) is confounded with each `group` variable and how much of each distance it explains, and can write batch-corrected counts (MMUPHin). Off while `batch: column` is empty. See [Batch effects](#batch-effects).
14. `qc`: reads per sample, Good's coverage, rarefaction curves, and what the DA prefilter settings keep. It has no on/off switch: it runs whenever its target is requested. See [QC report and decontam](#qc-report-and-decontam).
15. `decontam`: flags contaminant features with the R package decontam, from negative controls or DNA concentrations, and writes a cleaned feature table and mapping file. Off until `decontam: enabled: true`. See [QC report and decontam](#qc-report-and-decontam).
16. `clinical`: features whose abundance or prevalence is associated with clinical variables (MaAsLin 3), adjusted for covariates and optionally for repeated samples per person. Off while `clinical_association: variables` is empty. See [Clinical association](#clinical-association).
17. `siamcat`: a cross-validated classifier (SIAMCAT) that tells case samples from control samples, with its AUROC and the features it relies on. Off while `siamcat: label_column` is empty. See [SIAMCAT machine learning](#siamcat-machine-learning).
18. `source_tracking`: the share of each sink sample that resembles each source environment, with FEAST and/or SourceTracker2. Off until `feast` or `sourcetracker2` is `true` under `source_tracking`. See [Source tracking](#source-tracking).
19. `netcomi`: association networks (NetCoMi) for every level of each `group` variable, and a comparison of the networks of each pair of levels. Off until `netcomi: enabled: true`. See [NetCoMi](#netcomi).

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
- Model names may contain only letters, digits, `_`, `.` and `-`, and must start with a letter, a digit or `_`, because they become part of file names.
- Samples with a missing value in any column of the model are left out, and so are samples with a non-finite alpha value (e.g. the InvSimpson of an empty sample). The header gives the number used and the number dropped.
- Notes from the fit are written under the header. A "boundary (singular) fit" note means the random-effect variance was estimated as 0, so the model is effectively an `lm`.
- A small Shapiro-Wilk p-value means the residuals are not normal. The non-parametric tests of the `alpha` target are then the safer reading.

## Batch effects

The `batch` target checks whether a batch column of the mapping file (sequencing run, plate, extraction kit, ...) is confounded with each `group` column, and how much of each beta diversity distance it explains. Optionally it writes batch-corrected counts with MMUPHin (Ma et al. 2022, *Genome Biology*).

Enable it in `falaphyl.yaml` (the block is off while `column` is empty):

```yaml
batch:
     column: run        # the batch column of the mapping file; "" = off
     correct: false     # true = also write batch-corrected counts (MMUPHin::adjust_batch); opt-in
```

Run it with `snakemake batch --cores all --use-conda`. Outputs, per sample:

- `data/batch/{sample}/batch_diagnostics.tsv`, in sections:
  - for each `group` column, the group × batch table of sample counts;
  - the association test: Fisher's exact test when any expected count is below 5, otherwise Pearson's chi-square, with Cramér's V; the `flag` column reads `CONFOUNDED` when V > 0.5;
  - on each distance in `distances`, the `adonis2` R² and p of the batch alone (model `batch`) and of the group and the batch together, each adjusted for the other (`by = "margin"`, model `<group> + <batch>`).

  Samples with no batch or group value are left out, and the header says how many.
- `data/plots/batch_{sample}/PCoA_batch–{dist}.svg`: a PCoA of each distance coloured by batch, with the first `group` column as shapes and the adonis2 results in the subtitle.
- With `correct: true`: `data/{sample}_batchcorrected.biom` and `data/{sample}_batchcorrected.txt`. These are the counts corrected by `MMUPHin::adjust_batch`, with every `group` column kept as a covariate so its differences are preserved, and the mapping file of the corrected samples (their lines of `data/{sample}.txt`, unchanged). The corrected counts are also written to `data/batch/{sample}/batchcorrected_counts.tsv`. The correction runs after the diagnostics.

  To run the rest of the pipeline on the corrected counts, set `mysample: {sample}_batchcorrected` and `correct: false`. With `correct: false` the correction rules are not defined, so the corrected files are plain inputs: Snakemake never re-runs the correction or deletes them, whatever you change in `group`, `batch` or the mapping files, and your edits to `data/{sample}_batchcorrected.txt` stay. Keep `column` set to re-run the diagnostics on the corrected data, or clear it. (With `correct: true`, the `batch` target would correct the corrected table again.)

  While `correct` is `true`, changing `group`, `column`, `distances` (the correction waits for the diagnostics), the counts or `data/{sample}.txt` re-runs the correction and overwrites both corrected files. So add any `<group>_color` columns to `data/{sample}.txt` before correcting (they are copied over), or edit the corrected copy after switching `correct` to `false`.

Caveats:

- Correction is opt-in. When the batch is confounded with a group of interest, correction can remove real signal: it cannot fully tell batch differences from group differences, so part of the real group differences may be removed with the batch. When a group is CONFOUNDED with the batch (Cramér's V > 0.5), the module still writes the corrected table, but a warning goes to the log (`data/logs/batch_correct–{sample}.txt`) and to the diagnostics.
- When the batch and a group are completely confounded, some group difference is exactly a batch difference, so MMUPHin cannot separate them. This happens, for example, when each batch holds a single level of the group (one batch per level, or several batches nested in each level). It depends on the design, not on V, and can happen with V ≤ 0.5. The diagnostics are still written, with a WARNING that MMUPHin cannot correct and that no corrected table will be written; then the correction stops with that error. Set `correct: false`.
- A `group` column that the other `group` columns determine adds nothing to the correction, so it is not added as a covariate. For example, `Env` determines `SourceSink`: every Env `sink` sample is a SourceSink `sink`. Its differences are still preserved through the other columns, and the log and the diagnostics say so.
- Samples with no batch or group value are left out of the corrected table and its mapping file, with a warning in the log.
- MMUPHin adjusts log relative abundances, then writes counts back at each sample's original depth (rounded), so zeros stay zero and the corrected table is still a count table.
- The adonis2 permutations here are free (999). For repeated measures, use `beta_models`, whose permutations follow the model's `blocks` or the top-level `beta_blocks`.

## QC report and decontam

**QC report** (target `qc`). It runs only when you ask for it, so there is no switch: `snakemake qc --cores all --use-conda`. For each sample in `mysample` it writes:

- `data/qc/{sample}/depth_summary.tsv`: per sample, the reads, the observed features and Good's coverage (1 − singletons / reads; it is 1 everywhere when the table has no singletons, e.g. DADA2 output).
- `data/plots/qc_{sample}/depth_histogram.svg` and `rarefaction_curves.svg`: the reads per sample and the rarefaction curves (`vegan::rarefy`), one panel per `group` column, coloured by its values. Each curve has `qc: rarefaction_steps` points (50 by default).
- `data/qc/{sample}/DA_filter_effect.tsv`: one row per `DA_minabund` × `DA_minread` × `DA_minsample` combination, with the features kept, the features pooled into "Others" and the % of reads still in individual features. It reproduces `DAtest::preDA` as the `diff` target applies it, including the cases where nothing is filtered (all three are 0, so preDA is skipped) and where preDA stops the DA run (the `note` column: "No features to group!" when no feature would be pooled, "All features would be grouped as 'Others'!", or a feature already named "Others"). Caveat: the table is computed on the whole feature table, while `diff` filters each pairwise comparison of the `group` separately, so its counts can differ a little. If one of the three lists is empty, the table has a header and no rows.

**decontam** (target `decontam`). Off until `decontam: enabled: true`; while it is off, its rules do not exist, so it never writes or remakes a file in `data/`. It scores every feature with the R package decontam and removes the contaminants:

- `method: prevalence`: contaminants are more prevalent in the negative controls (the samples whose `neg_column` equals `neg_value`, e.g. extraction and PCR blanks) than in the true samples. It needs negative controls in the mapping file and in the biom file. It cannot flag a contaminant that is present in every sample. `conc_column` is not used (set it to `""` if you have no concentrations).
- `method: frequency`: the share of a contaminant falls as the DNA concentration (`conc_column`, a positive number for every sample, blanks included) rises. Negative controls, when `neg_column` is set, are left out of this fit and removed from the cleaned table; with no negative controls, set `neg_column: ""`.
- `method: combined`: both scores combined (Fisher's method); needs both columns.
- A feature is a contaminant when its score is below `threshold` (decontam's default 0.1). What 0.5 means depends on the method: with `prevalence` it flags the features that are more prevalent in the negative controls than in the true samples (when the two prevalences are almost equal, the call can go either way); with `frequency`, the features whose share is fitted better by 1/concentration than by a constant; with `combined`, the features whose two scores multiply to less than about 0.19.

Outputs:

- `data/qc/{sample}/decontam_scores.tsv`: Feature, p (the decontam score), contaminant (TRUE/FALSE), prev_neg and prev_pos (the number of negative controls and of true samples in which the feature is present), sorted by p.
- `data/{sample}_decontam.biom` and `data/{sample}_decontam.txt`: the feature table without the contaminants, the negative-control samples and features left with no reads, and the mapping file without the negative controls.
- A true sample left with no reads once the contaminants are removed (all its reads were contaminants, or it had none) is dropped from both files, and `data/logs/decontam–{sample}.txt` names it; kept, it would enter every analysis as an empty sample. If no true sample has reads left, decontam stops.

To run the rest of the pipeline on the cleaned data, set `mysample` to `{sample}_decontam` (for example `july21_decontam`) and run the usual targets. Keep `decontam: enabled: true` while you do, if you want Snakemake to make the cleaned files when they are missing and remake them when `{sample}` changes; with decontam off, the files in `data/` are used as they are, like any raw input. Caveats: the prevalence method needs negative-control blanks (for example extraction and PCR blanks) sequenced alongside the samples, the frequency method needs the DNA concentration of every sample, measured before pooling, and combined needs both. A missing column, a missing or non-positive concentration, or a prevalence or combined run without negative controls stops with a message naming the config key. While decontam is on, do not give a raw biom file a name ending in `_decontam` if a file without that suffix is also in `data/`: Snakemake would treat it as the cleaned version of that file and overwrite it.

Example: `snakemake qc decontam --cores all --use-conda`

## Clinical association

Finds taxa whose abundance or prevalence is associated with a clinical variable, such as probing depth, using MaAsLin 3 with TSS normalization and a log transform. Each variable gets its own model, adjusted for the covariates. When a person gives several samples (sites or visits), set `random_effect` (for example `subject_ID`) to add a random intercept per person.

To switch it on, list the variables under `clinical_association` in `falaphyl.yaml` (an empty `variables` list means off):

```yaml
clinical_association:
     variables: [probing_depth]
     covariates: [age, smoking]
     random_effect: subject_ID
     min_prevalence: 0.1
```

Run it with the target `clinical`: `snakemake clinical --cores all --use-conda`

Outputs, for each variable:
- `data/clinical/{sample}/{variable}_associations.tsv`: one row per feature and model, with `Feature`, `model` (`abundance` or `prevalence`), `coef`, `stderr`, `pval`, `qval`, `N` and `N_not_zero`, followed by `contrast` and `error`.
- `data/plots/clinical_{sample}/{variable}_top.svg`: the coefficients (± 1 SE) of the features with q < 0.25 and no note in `error`, at most the 25 with the smallest q. If no feature passes, the plot says so.
- The log `data/logs/clinical–{sample}–{variable}.txt` gives the number of samples analysed and dropped, how many associations passed, and how many rows with q < 0.25 were left out because MaAsLin 3 flagged them.

Reading the table:
- In the abundance model `coef` is a log2 fold change. In the prevalence model it is the change in the log odds that the feature is present.
- MaAsLin 3 standardizes numeric variables, so their `coef` is per standard deviation. `contrast` then reads `per SD (x)`, where x is the SD in the samples analysed; divide `coef` by x to get the effect per unit. A categorical variable has one row per level against the reference level, which is the first level in sort order, and `contrast` reads, for example, `B vs A`.
- `pval` is MaAsLin 3's `pval_individual`. `qval` is the Benjamini–Hochberg adjustment over the rows of this table that MaAsLin 3 tested: the variable's abundance and prevalence p-values for every feature (and every level of a categorical variable). Covariates change the fits but not this family. MaAsLin 3's own `qval_individual` also pools the covariates' p-values, which are not reported here; a covariate with many associations would then make the variable's q-values too small. In the abundance model MaAsLin 3 tests each coefficient against the median coefficient of all features, its correction for compositional data.
- `error` is MaAsLin 3's note on that fit, or `NA`. Examples: `All logistic values are the same` (a feature present in every sample has no prevalence model) and `Prevalence association possibly induced by stronger abundance association`. Rows with a note keep their p- and q-values in the table, but they are not plotted or counted as associations in the log.

Repeated samples per person (`random_effect`):
- The random-effect column is a grouping label, so text or numeric IDs both work.
- With fewer than 4 samples per person on average, a logistic random intercept often inflates prevalence coefficients and deflates their p-values. The prevalence model then uses the person as a fixed effect instead, as MaAsLin 3 advises (`small_random_effects`); the abundance model keeps the random intercept. The log and the plot subtitle say when this applies.
- In that case a variable that does not vary within a person (for example smoking status) has no prevalence estimate: its prevalence rows are `NA`, with a note in `error`. Its abundance rows are still estimated. For such a variable MaAsLin 3 recommends one sample per person, or per-person means. Covariates that do not vary within a person are absorbed by the per-person fixed effects in the prevalence model.

Caveats:
- Samples with a missing value in the variable, a covariate or the random effect are dropped. The log and the plot subtitle give the count, for example `n = 57 (3 dropped: missing age)`.
- Features present in no more than `min_prevalence` of the samples are not tested.
- A name that is not a column of the mapping file stops the run with a message naming the column and the config key.

## SIAMCAT machine learning

Target `siamcat`: trains a cross-validated classifier with [SIAMCAT](https://bioconductor.org/packages/SIAMCAT/) that tells case samples from control samples using the feature table, and reports how well it does. Off while `siamcat: label_column` is `""`.

Configuration (`siamcat` in `falaphyl.yaml`):

- `label_column`: the mapping-file column with the classes (e.g. `condition`); `""` turns the module off.
- `case`: the level treated as case. `control`: one or more levels, comma-separated (or a YAML list); `""` means every other level. Samples of any other level are left out. Put levels such as `"yes"` and `"no"` in quotes; unquoted, YAML reads them as true and false.
- `method`: `lasso`, `enet` (elastic net), `ridge` or `randomForest`.
- `folds` and `resample`: the number of cross-validation folds and how many times the split is repeated.
- `block_column`: a column such as `subject_ID`. All samples that share a value stay in the same fold, so a model is never tested on a subject it was trained on. Use it whenever there are several samples per subject. Samples with no value in it are dropped.

A label, block, case or control that is not in the mapping file stops the run with a message naming the config key. So does a cross-validation design that the samples cannot support (see the minimum design under Caveats).

How it works: counts become relative abundances, features whose maximum relative abundance is below 0.001 are dropped (SIAMCAT's abundance filter), and the rest are normalised with `log.std`. Neither step uses the labels. There is no separate feature selection; lasso and elastic net select features only while fitting each training fold. One model is fitted per fold and repeat, and each sample is predicted only by models that did not see it.

Outputs, where `{label}` is `label_column` and `{method}` is `method`:

- `data/siamcat/{sample}/{label}–{method}_performance.tsv`: AUROC with its 95% confidence interval and AUPRC, for the mean cross-validated prediction. The header gives the case and control levels, the number of samples in each, the samples left out, the number of features kept and the cross-validation design.
- `data/siamcat/{sample}/{label}–{method}_features.tsv`: SIAMCAT's weights for each feature that passed the filter (mean, median and SD over the fold models, the same relative to each model's total, and the share of models using the feature), largest first. For `lasso`, `enet` and `ridge`, the sign of a weight depends on the class order inside the fitted model (with the current packages, a negative weight points to the case), so the `direction` column names the group the feature points to, read from the model. `randomForest` weights are importances, with no direction.
- `data/plots/siamcat_{sample}/{label}–{method}_eval.svg`: SIAMCAT's ROC and precision-recall curves.
- `data/plots/siamcat_{sample}/{label}–{method}_interpretation.svg`: SIAMCAT's interpretation plot: the features used by more than half of the models (for `randomForest`, those with a median relative importance of at least 0.01), their weights, their abundance per sample, and the metadata. If fewer than two features qualify, SIAMCAT cannot draw it; the file then says why and the log has a warning.

Caveats:

- The 95% CI (DeLong) treats samples as independent. With several samples per subject it is too narrow, even when `block_column` keeps the folds honest.
- The `log.std` means and SDs are computed on all samples before the split, as in SIAMCAT's standard workflow. This uses no label information.
- Minimum design. SIAMCAT needs more than 5 samples in each class, and every training set must keep at least 4 samples of each class (glmnet's internal cross-validation stops when a subset has fewer than 2 of a class).
  - Without `block_column` the folds are stratified. `folds` can be at most the size of the smaller class, and with 3 or more folds every training set keeps 4.
  - With `block_column`, whole blocks go to a fold at random, without stratification. `folds` can be at most the number of blocks, and each class needs at least 4 samples outside its largest block, so the block column cannot be the label column. A small class can still lose most of its samples to one fold by chance. More folds hold out fewer samples per fold, up to one block per fold.
  - A design that does not fit stops the run with a message naming the config key to change. Small data sets give unstable models; read the AUROC with its interval.
- With `lasso` and `enet` the script calls `train.model(min.nonzero = 0)`. SIAMCAT 2.14 mis-indexes its lambda choice for any other value and often returns models without features.

Example: `snakemake siamcat --cores all --use-conda`

## Source tracking

Estimates, for each sink sample, the share that resembles each source environment, plus an `Unknown` share for what none of the sources explains. There are two engines, each with its own checkbox: FEAST (`FEAST::FEAST` from [cozygene/FEAST](https://github.com/cozygene/FEAST), installed at a pinned commit) and SourceTracker2 (`sourcetracker2 gibbs` from bioconda `sourcetracker` 2.0.1, with its default Gibbs settings). Source tracking estimates shared composition (similarity to a source), not transmission or its direction: a sink can resemble a source because both draw on the same wider community, not because one seeded the other, and resemblance cannot show which way microbes moved.

To enable it, set `feast: true` and/or `sourcetracker2: true` under `source_tracking` in `falaphyl.yaml`. The other keys:

- `sourcesink_column`: mapping column that marks each sample as `source` or `sink` (any case). Samples with another value or a blank are left out.
- `env_column`: the environment of each source sample, for example saliva, plaque and tongue. Each environment needs at least 2 source samples, and none may be called `Unknown`.
- `id_column` (optional), for example a subject ID: each sink is then compared only with the sources that share its value. A sink with no such source stops the run with "no sources for sink ...". FEAST also needs at least 2 source samples for each sink (see the caveats).
- `rarefaction_depth`: SourceTracker2 rarefies each sink and each pooled source environment to this many reads, so every source and sink sample needs at least this many. FEAST rarefies to the lowest read depth among the source and sink samples (COVERAGE), which affects its `Unknown` share (see the caveats).
- `runs`: repeated runs with the seeds 1 to `runs`. The tables give the mean over runs and, in the `_sd` columns, the SD.
- `compare_by` (optional): a mapping column. Each source's share in the sinks is compared between its groups (Wilcoxon rank-sum for 2 groups, Kruskal-Wallis for more, Benjamini-Hochberg adjusted).

Run it with `snakemake source_tracking --cores all --use-conda`. With both checkboxes off, the target does nothing.

Outputs, per engine (`feast` or `sourcetracker2`):

- `data/source_tracking/<sample>/<engine>_proportions.tsv`: one row per sink with the mean share of each source environment and `Unknown`, and their SD over runs (`<source>_sd`).
- `data/source_tracking/<sample>/<engine>_loo.tsv`: the leave-one-out check that the sources can be told apart. Each source sample is classified against the other source samples. Per environment, `own_mean` is the mean share its samples get from their own environment, `n_assigned_back` the number of its samples whose largest share among the source environments is their own, and `Unknown` the mean share left unexplained.
- `data/source_tracking/<sample>/<engine>_by_<compare_by>.tsv` (with `compare_by`): one test per source.
- `data/source_tracking/<sample>/<engine>_summary.txt`: the settings, the mean shares, the leave-one-out table and the comparison. It starts with the caveat line.
- `data/plots/source_tracking_<sample>/<engine>_stacked.svg` (stacked bars per sink) and `<engine>_heatmap.svg`.

Caveats:

- If an environment is not assigned back to itself in the leave-one-out table, it is too similar to another to be separated, so its share in the sinks should not be read on its own. A low `own_mean` with a high `Unknown` is different: the samples are poorly explained by the other samples of their environment. SourceTracker2, which pools each environment into one profile, shows more `Unknown` than FEAST.
- `Unknown` is part of the answer, not an error: it is the share that none of the listed sources explains. With `id_column`, each sink has fewer sources to draw on, so `Unknown` is usually larger.
- FEAST needs at least 2 source samples for each sink. With only 1, it cannot estimate the `Unknown` share: it builds the unknown profile only from the taxa that the one sample lacks, so that sample gets nearly all of the sink (about 0.99 in a test where the planted share was 0.33 to 0.42). With `id_column`, the FEAST jobs therefore stop when an id has fewer than 2 source samples, and name its sinks. Give those ids more source samples, leave their sinks out of the source/sink column, set `id_column` to `""`, or run SourceTracker2 alone: it pools each environment and has no such limit. The design log (`data/logs/source_tracking–<sample>–design.txt`) gives the number of source samples per sink.
- FEAST's `Unknown` share depends on COVERAGE, the depth it rarefies every sample to, and shrinks as COVERAGE falls. Because COVERAGE is the lowest depth among the source and sink samples, one shallow sample changes the shares of every sink: in the test data, cutting one sink from 18,776 to 986 reads lowered the mean `Unknown` share of all sinks from 0.24 to 0.04. When COVERAGE is below a quarter of the median depth, the FEAST logs, the summary and the plot captions say so, name the samples below that line, and give the COVERAGE without them. To raise COVERAGE, leave those samples out of the source/sink column.
- The leave-one-out check always uses all source samples, whatever `id_column` says.
- SourceTracker2 is slow (around 20 seconds per sink and run in local tests), so each engine, analysis (sinks or leave-one-out) and run is a separate job; give Snakemake several cores to run them in parallel.
- SourceTracker2 2.0.1 has no seed option and its `--loo` mode fails, so the pipeline seeds its random number generator for each run, and does the leave-one-out check by making each source sample the sink in turn. With `id_column`, FEAST is run once per id with that id's sources.

## NetCoMi

Association networks with NetCoMi (Peschel et al. 2021) for every level of each `group` column, and a comparison of the networks of each pair of levels with `netCompare`. Switch it on in `falaphyl.yaml` and run the target `netcomi`:

```yaml
netcomi:
     enabled: true
     method: spieceasi        # spieceasi | sparcc | spring | pearson (Pearson correlation of CLR-transformed counts, pseudocount 0.5)
     compare: true            # netCompare between each pair of levels of each `group` column
     permutations: 0          # permutation tests of the differences; 0 = no tests (the default, fast), otherwise at least 2; 1000 for p-values (slow, see below)
     top_features: 50         # number of nodes
     min_samples: 10          # fewest samples a level needs for a network
```

> snakemake netcomi --cores all --use-conda

- Nodes: the `top_features` most abundant features (mean relative abundance over all samples with a value in the column). Every level of the column uses the same nodes, so each pair of networks can be compared. Samples without a value in the column are not used; the comparison file says how many.
- `spieceasi` and `spring` estimate sparse networks themselves: StARS picks the penalty from a path of values that starts at lambda.max, the empty network (`spieceasi`: 100 values down to 0.01 lambda.max, stability threshold 0.05; `spring`: SPRING's 20 values down to 0.01 lambda.max, threshold 0.1). For `sparcc` and `pearson`, an edge is kept when its association passes a t-test (adaptive Benjamini-Hochberg, alpha 0.05).
- Hubs are the nodes whose eigenvector centrality is above the 95% quantile of their network. They are called *putative hubs*: a statistical label, not evidence that a taxon is a keystone.

Outputs:

- `data/network_netcomi/{sample}/{group}–{level}–edges.tsv`: the edges of the network of each level (`feature1`, `feature2`, `association`, `dissimilarity`, `adjacency`). The log `data/logs/netcomi–{sample}–{group}–{level}.txt` says why a table is empty (too few samples, no reliable network, or no edges).
- `data/network_netcomi/{sample}/{group}–{levelA}_vs_{levelB}–netCompare.txt` (with `compare: true`): global network measures, the Jaccard index of the most central nodes and of the putative hubs, the adjusted Rand index of the two clusterings, the graphlet correlation distance, the nodes whose centralities differ most, the putative hubs of each network, and the full IDs behind shortened node labels. With `permutations` above 0, the differences get permutation p-values; the header says how the labels were permuted.
- `data/plots/netcomi_{sample}/{group}–{levelA}_vs_{levelB}.svg`: both networks side by side in the same layout. Putative hubs have a black border and a bold label; node colour is the cluster and node size the abundance.

Caveats:

- Runtime: on the test data (50 nodes, 20 samples per level) one network took about 1 s with `pearson`, 2 s with `sparcc`, 5-10 s with `spieceasi` and 30-45 s with `spring`. Every permutation re-estimates both networks: a `spieceasi` comparison with 100 permutations took 10-11 minutes on 2 cores of a busy laptop (the whole run on the test data with 100 permutations, 3 networks and 3 comparisons, took 32 minutes), and `spring` takes about an hour or more per comparison (4 permutations of `spring` took 3.5 minutes on 4 cores). With `permutations: 1000`, one comparison on 4 idle cores at native speed takes about 8 minutes with `pearson` on the test data, 40 minutes at 50 nodes and 100 samples per level, 2.2 hours at 200 nodes and 10.5 hours at 500 nodes; with `spieceasi`, about 1-1.6 hours on the test data and 20-37 hours at 200 nodes; with `spring`, about 4.3-6.4 hours on the test data. The amd64 Docker image on an Apple-silicon Mac runs under emulation and takes about 5-12 times as long (days for `spieceasi`). The permutations run on up to 4 cores. Each worker is a full R process holding about 1 GB (pearson) to 1.4 GB (spieceasi), on top of about 1.5 GB for the main process: about 5-7.5 GB with 4 workers, natively and in the image. A column with k levels gives k(k-1)/2 comparisons.
- A level needs at least `min_samples` samples with counts (default 10). With fewer, its edge table is empty and its comparisons say why. Do not lower it much for `spieceasi` or `spring`: StARS judges the stability of edges over subsamples of 80% of the samples, so a level of 3 samples has only 3 different subsamples. On the test data, StARS picked the densest network on the path with 3 samples and the empty one with 4 or 5.
- No reliable network: when StARS picks either end of its path, the network is not a stability selection. The first value (lambda.max) is the empty network: the next smaller penalty already gave unstable edges. The last value is picked when no penalty gave unstable edges, which happens with too few samples. Such a network's edge table is empty, its log says why, and its comparisons are reported as not possible. Associations below 1e-10 in absolute value are numerical noise and are not edges.
- When a network has no edges, the comparison file says the comparison is not possible and lists the measures of the other network.
- Permutation tests: `permutations` is 0 by default, which runs no permutation tests (netCompare still reports the differences, the Jaccard indices and the adjusted Rand index); otherwise it must be at least 2. The smallest possible p-value is 1/(permutations + 1): 0.0099 with 100, which the adjustment across nodes (adaptive Benjamini-Hochberg) rarely brings below 0.05, so use 1000 when you want p-values. When two levels have fewer distinct permutations of their labels than `permutations` (3 and 4 samples have 35), the exact test with all of them is run, and the comparison file says so.
- Repeated measures: if the mapping file has the subject column (config key `subjectID`) and each subject has exactly one sample in each of the two levels, the permutation tests are paired: labels are swapped only within a subject. Otherwise the labels are shuffled freely, which assumes independent samples (different subjects in each level). The header of the comparison file says which applies. It warns that the p-values are not valid when subjects have more than one sample in the two levels. For a paired test when some subjects miss a sample in one level, leave the `group` value of their other samples empty. The network of a level also treats its samples as independent.
- `sparcc` is a randomised estimator, so the network of a level inside a comparison can differ slightly from its edge table. The other methods give the same network in both.
- The values of a `group` column become part of file names: they must not contain `/`, an en dash or `_vs_`.
- Node labels in the plot and the comparison file are the deepest named taxonomy rank of the feature ID (e.g. `g__Streptococcus`; empty ranks such as `g__` are skipped), made unique. The comparison file lists the full feature ID of every shortened label.
