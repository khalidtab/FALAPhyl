# FALAPhyl analysis expansion: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Add the user-approved analyses to FALAPhyl: multi-variable PERMANOVA with optional dbRDA/RDA/CCA, new DA methods run *inside DAtest*, FEAST/SourceTracker2 source tracking, QC, decontam, composition/core/UpSet plots, batch-effect checks, taxon–clinical associations, NetCoMi, SIAMCAT and mixed-model alpha diversity.

**Architecture:** Each new analysis is a self-contained module: one `workflow/rules/<module>.smk`, its `workflow/scripts/<module>*.R` (or `.py`), and a conda env in `workflow/envs/`. Each module is switched on by its own block in `data/falaphyl.yaml` and exposed as a named Snakemake target. New DA methods plug into DAtest through its custom-method hook (`DA.zzz` / `testDA(tests = "zzz")`), the same route CPLM uses today, so DAtest still runs all methods against each other.

**Tech Stack:** Snakemake 7.32.4 (the Docker base image `snakemake/snakemake:v7.32.4`), R ≥ 4.5 conda envs (bioconda + conda-forge), vegan 2.7, DAtest (GitHub Russel88/DAtest), ANCOMBC 2.14, maaslin3 1.2, MicrobiomeStat 1.4 (LinDA), GUniFrac 1.9 (ZicoSeq), ALDEx2, FEAST (GitHub cozygene/FEAST), SourceTracker2 (bioconda `sourcetracker` 2.0.1, Python 3.8 env), decontam, MMUPHin, NetCoMi (GitHub stefpeschel/NetCoMi), SIAMCAT, lmerTest.

**Spec:** The user's decisions of 2026-12-09 (in the conversation) plus `/Users/khaled/Downloads/kuadr/reports/Microbiome methods for FALAPhyl.md`. The decisions:
- Yes: multi-variable adonis2. CCA, dbRDA and RDA are optional.
- DA: the new methods run as parts of DAtest, so DAtest compares them against each other. ANCOM-BC is replaced by ANCOM-BC2.
- FEAST and SourceTracker2 are each a checkbox (true/false) in the config.
- Yes: QC report on sequencing depth and filtering, decontam, composition/core microbiome/UpSet plots, batch effects, taxon association with clinical variables, NetCoMi, SIAMCAT, mixed models.
- No: PICRUSt2.

## Global Constraints

- Existing targets (`alpha beta breakdown network diff paired_alpha paired_beta paired_diff`) and existing config keys must keep working unchanged when no new config block is set.
- Every new module is off by default (`enabled: false`, or an empty list) except `qc` and `composition`, which run on the `qc` and `composition` targets only.
- File naming follows the repo's convention: `data/<area>/<sample>/<analysis>–<dist>–<group>.<ext>`, using the en dash `–`. Logs go in `data/logs/`.
- Inputs: the feature table `data/tsv/{sample}.tsv` (output of `filter_biom`) and the mapping file `data/{sample}.txt`. The first column is the sample ID.
- Scripts use `optparse` CLIs, `Rscript --vanilla`, `set.seed(1234)`, and write SVG plots sized by `config["width"][0]` and `config["height"][0]`.
- Every new env YAML gets a matching `<env>.linux-64.pin.txt`, generated with `CONDA_OVERRIDE_GLIBC=2.28 micromamba create --platform linux-64 --dry-run --json`, and a rule in `workflow/build.snakefile` so the Docker image pre-builds it.
- GitHub-only R packages are installed by an env's `post-deploy.sh` at a pinned commit SHA, never at a moving branch.
- Missing config columns stop the run with a message naming the column and the config key. They never cause a silent skip.
- No commits are made until the user approves committing on `feature/analysis-expansion`.

## Review Focus

1. **A formula term that is not a mapping-file column** (a typo in `beta_models`, `alpha_models` or `clinical_association`) must stop with an error that names the column. *Test:* in `tests/test_beta_models.R`, `formula = "condition + not_a_col"` exits non-zero and stderr contains `not_a_col`.
2. **NA values in covariate columns.** adonis2 and lmer drop rows silently, and the distance matrix then mismatches. Subset to complete cases, and report how many samples were dropped in the output header. *Test:* the synthetic data has 3 NA ages, and the adonis2 output header reads `n = 57 (3 dropped: missing age)`.
3. **A blocked permutation where the term does not vary within blocks.** This gives meaningless p-values. Warn, and write `NA` for the p-value of that term. *Test:* `blocks: subject_ID` with the between-subject term `smoking` gives `NA` and a warning line in the output.
4. **The custom DA wrapper returns fewer features than it was given** (internal filtering in ANCOM-BC2, MaAsLin3 or LinDA). DAtest's spike-in scoring then mis-aligns. Every wrapper must return all input features, filling `pval = 1` for dropped ones. *Test:* `tests/test_da_custom.R` asserts `nrow(out) == nrow(count_table)` for every method.
5. **Source tracking with a sink that has no sources of the same `id`, or an env with 1 sample.** Stop with a clear message instead of a FEAST crash. *Test:* `tests/test_source_tracking.R` with an orphan sink expects a non-zero exit and `no sources for sink` in stderr.

---

### Task 0: Test fixture and harness

**Files:**
- Create: `tests/data/make_test_data.R`, `tests/data/test.tsv`, `tests/data/test.txt`, `tests/helpers.R`, `tests/run_all.R`, `tests/falaphyl_test.yaml`

**Interfaces:**
- Produces: `tests/data/test.tsv`, in the same format as `data/tsv/{sample}.tsv` (read `workflow/scripts/filter_biom.R` for the exact header). It has 120 features × 60 samples of negative-binomial counts: 10 features enriched 4× in `condition == "B"`, 2 contaminant features that are high in `neg_control == "yes"` and inversely proportional to `dna_conc`, and features 1–20 named `"k__Bacteria; ...; g__GenusN"`.
- Produces: `tests/data/test.txt` with the columns `#SampleID, condition (A/B/C, 20 each), age (3 NA), smoking (yes/no, constant within subject), subject_ID (20 subjects × 3 visits; visit nested in condition), visit, batch (run1/run2, partially confounded with condition), probing_depth (numeric, correlated with 5 features), SourceSink (source/sink), Env (saliva/plaque/tongue for sources, sink for sinks), st_id, neg_control (yes/no; 4 blanks), dna_conc`.
- Produces: `run_script(script, args) -> list(status, stdout, stderr)` in `tests/helpers.R`, which runs `Rscript --vanilla` with `R_LIBS` set to the test library.

- [ ] Write the generator with `set.seed(42)` and commit its outputs, so the tests are deterministic.
- [ ] Have `tests/run_all.R` source every `tests/test_*.R` and print PASS or FAIL per file. It exits 1 on any failure.
- [ ] `tests/falaphyl_test.yaml` is `data/falaphyl.yaml` with every new module enabled against the test columns. It is used for `snakemake -n` DAG checks.
- [ ] Run: `Rscript tests/data/make_test_data.R && Rscript tests/run_all.R`. Expected: `0 test files` and exit 0.

### Task 1: Multi-variable PERMANOVA (adonis2) and optional constrained ordination

**Files:**
- Create: `workflow/scripts/beta_models.R`, `workflow/scripts/constrained_ordination.R`, `workflow/rules/beta_models.smk`, `workflow/report/beta_models.rst`, `tests/test_beta_models.R`
- Modify: `data/falaphyl.yaml` (new block after `distances`), `workflow/snakefile` (include), `README.md`

**Interfaces:**
- Consumes: `data/distance/beta_div/{sample}–{dist}.tsv` from the existing `beta_div` rule. For RDA on PhILR, it consumes the PhILR coordinates: extend `philr.R` to also write `data/distance/beta_div/{sample}–PhILR_coords.tsv`.
- Config:
  ```yaml
  beta_models:          # empty list = off
    - name: main
      formula: "condition + age + smoking"   # RHS only; columns of the mapping file
      by: margin                             # terms | margin | onedf | none
      blocks: ""                             # column for restricted permutations (how(blocks=))
      permutations: 999
  constrained_ordination:                    # each runs once per beta_models entry
    dbrda: false        # vegan::dbrda on each distance in `distances`
    rda: false          # vegan::rda on CLR counts (and on PhILR coordinates when PhILR is a distance)
    cca: false          # vegan::cca on counts; prints a compositional-data caveat in the output
  ```
- Produces: the targets `beta_models` and `constrained_ordination`. Outputs:
  - `data/distance/ADONIS_models/{sample}/adonis2–{dist}–{model}.txt`
  - `data/distance/ORDINATION/{sample}/{method}–{dist}–{model}.txt`, containing `anova` by terms, margin and axis, plus adjusted R²
  - `data/plots/ordination_{sample}/{method}–{dist}–{model}.svg`, a triplot with the samples coloured by the first formula term

- [ ] Write `tests/test_beta_models.R`:
  - the output exists for `condition + age + smoking` with `by: margin`;
  - the R² column is present;
  - the `n = 57 (3 dropped: missing age)` header (Review Focus 2);
  - the `not_a_col` error (Review Focus 1);
  - the blocked between-subject term gives `NA` plus a warning (Review Focus 3).
- [ ] Run and confirm the test fails.
- [ ] Implement `beta_models.R` with `-i dist.tsv -m map -f formula -b by -k blocks -p perms -o out`. Use `vegan::adonis2(as.dist(D) ~ <formula>, data, by = ifelse(by == "none", NULL, by), permutations = how(blocks = ...))`. Subset D and the map to complete cases first. Interactions written in the formula (`a*b`) pass through unchanged.
- [ ] Implement `constrained_ordination.R` with `-t dbrda|rda|cca`. For `rda`, use the CLR of the counts with pseudocount 0.5, or the PhILR coordinates when `-i` is the coords file. Write `anova(..., by = "terms")`, `by = "margin"` and `by = "axis"`, `RsquareAdj`, and a ggplot triplot that shows the top 10 taxa arrows for rda and cca.
- [ ] Add the rules and the config block, with comments in the style of the existing YAML. Add the README command entries.
- [ ] Run `Rscript tests/run_all.R`: test_beta_models should PASS. Then run `snakemake -n beta_models constrained_ordination --configfile tests/falaphyl_test.yaml`: the DAG should resolve.

### Task 2: New DA methods inside DAtest, and moving the DAtest env to current R

**Files:**
- Create: `workflow/scripts/da_custom_methods.R`, `tests/test_da_custom.R`
- Modify: `workflow/envs/DAtest.yaml` and its `.linux-64.pin.txt` and `DAtest.post-deploy.sh`; `workflow/scripts/DA_test.R`, `DA_effectsize.R`, `DApair_test.R`, `DApair_effectsize.R`, `DApaired_test.R`, `testDA_subject.R`; `data/falaphyl.yaml` (method list docs); `README.md`

**Interfaces:**
- Produces: `falaphyl_custom_methods` in `da_custom_methods.R`, a named list of functions, each with the signature `function(count_table, predictor, paired = NULL, covars = NULL)`. Each returns a `data.frame(Feature, pval, pval.adj, Method, logFC)` with exactly `nrow(count_table)` rows, so it is usable as DAtest's `FUN` for `zzz`. The codes:
  - `abc2`: ANCOM-BC2 with `prv_cut = 0, lib_cut = 0, struc_zero = FALSE, pseudo_sens = TRUE`. Taxa with `passed_ss == FALSE` get `pval.adj = 1`. `rand_formula = "(1|paired)"` when `paired` is given.
  - `lin`: `MicrobiomeStat::linda`, with `formula = "~predictor"` or `"~predictor + (1|paired)"`, `prev.filter = 0`.
  - `ma3a` / `ma3p`: maaslin3, abundance and prevalence p-values respectively. `min_prevalence = 0`, `min_abundance = 0`, and `random_effects = "paired"` when paired.
  - `zic`: `GUniFrac::ZicoSeq`, with `prev.filter = 0`, `perm.no = 99`, and `strata = paired`.
  - `adxs`: ALDEx2 with the scale model `gamma = 0.5`; `t`-test for 2 groups, `kw` for more.
  - The existing `CPLM`, `ZICP`, `ZSCP` and `ZACP` move into this file, unchanged in behaviour.
- Produces: `run_custom_testDA(df, vec, code, effectSize, paired = NULL)` and `run_custom_DA(df, vec, code, paired = NULL)`. The six DA scripts call these whenever `mymethod %in% names(falaphyl_custom_methods)`. This replaces their duplicated if-chains for custom codes. The built-in DAtest codes keep their current branches.
- Removes `abc` (DAtest's `DA.abc` needs ANCOMBC 1.x). If `abc` is still in a user config, the run stops with "abc was replaced by abc2 (ANCOM-BC2)".

- [ ] Write `tests/test_da_custom.R`. On a 2-group subset of the fixture:
  - every code returns `nrow == nrow(count_table)`, all `pval` values lie in [0, 1], and the column names are exact (Review Focus 4);
  - for `lin`, `abc2` and `ma3a`, at least 5 of the 10 truly enriched features have `pval.adj < 0.05`;
  - `testDA(tests = "zzz", args = list(zzz = list(FUN = falaphyl_custom_methods$lin)), R = 2, effectSize = 4)` returns a `results` table with an `AUC` column.
- [ ] Run it; it should fail.
- [ ] Implement `da_custom_methods.R`, then refactor the six scripts to use the dispatcher. Keep the output TSV columns identical so that `DA_plot.R` and `DA_dunn.R` keep working.
- [ ] Rewrite `DAtest.yaml`:
  - unpinned current R (it solves to 4.5.3);
  - add `bioconductor-maaslin3`, `r-microbiomestat`, `r-gunifrac`, `bioconductor-ancombc`, `bioconductor-bayseq`, `r-samr`, `r-pscl`, `r-statmod`, `bioconductor-impute`;
  - drop the dead channels `r_test`, `skyblued` and `anaconda`.

  In `post-deploy.sh`, install DAtest and Tweedieverse via `remotes::install_github("Russel88/DAtest@<sha>")` and `remotes::install_github("himelmallick/Tweedieverse@<sha>")`, pinned to their current HEAD SHAs. Regenerate the pin file.
- [ ] Verify the pin file has `r-base 4.5.x` and `bioconductor-ancombc 2.14`, and that `Rscript tests/run_all.R` passes test_da_custom.
- [ ] Run `snakemake -n diff paired_diff --configfile tests/falaphyl_test.yaml`, with `DA_tests` containing `abc2, lin, ma3a, ma3p, zic, adxs, wil`. The DAG should resolve.

### Task 3: Source tracking (FEAST and SourceTracker2 options)

**Files:**
- Create: `workflow/scripts/source_tracking_feast.R`, `workflow/scripts/source_tracking_st2.sh`, `workflow/scripts/source_tracking_summary.R`, `workflow/rules/source_tracking.smk`, `workflow/envs/feast.yaml` (with `post-deploy.sh` and pin), `workflow/envs/sourcetracker2.yaml` (Python 3.8, `sourcetracker=2.0.1`, numpy<1.24, pandas<2; with pin), `tests/test_source_tracking.R`

**Interfaces:**
- Config:
  ```yaml
  source_tracking:
    feast: false            # checkbox
    sourcetracker2: false   # checkbox
    sourcesink_column: SourceSink   # values: source / sink
    env_column: Env                 # source environment labels
    id_column: ""                   # optional: each sink is only compared with sources sharing this id
    rarefaction_depth: 1000         # used by SourceTracker2; FEAST uses its own default
    runs: 5                         # repeated seeded runs; mean ± SD reported
    compare_by: ""                  # optional mapping column to compare sink proportions between groups
  ```
- Produces: the target `source_tracking`, with outputs:
  - `data/source_tracking/{sample}/{engine}_proportions.tsv`: sinks × (sources + Unknown), mean of the runs, with `_sd` columns;
  - `{engine}_loo.tsv`: leave-one-source-out, giving the proportion assigned back to its own env, which validates that the sources are distinct;
  - `data/plots/source_tracking_{sample}/{engine}_stacked.svg` and `{engine}_heatmap.svg`;
  - `{engine}_by_{compare_by}.tsv`: Kruskal–Wallis or Wilcoxon per source, BH-adjusted.

  The summary file starts with the line `# Shared ASVs indicate similarity to a source, not transmission.`
- FEAST is called via `FEAST::FEAST(C = counts(samples×features), metadata = data.frame(Env, SourceSink, id), different_sources_flag = id_column != "", EM_iterations = 1000, COVERAGE = min depth)`.

- [ ] Write the tests for FEAST:
  - the proportions rows sum to 1 ± 1e-6;
  - the `Unknown` column exists;
  - the LOO table has one row per source env;
  - the orphan-sink error (Review Focus 5).

  For ST2, the test is skipped unless `sourcetracker2` is on PATH; if present, it is the same shape check.
- [ ] Run; it should fail.
- [ ] Implement the scripts and rules, adding the two engines to `rule source_tracking` input only when their checkbox is `true`. Add the config block, the README section, and the `build.snakefile` env rules.
- [ ] Run the tests (they should pass) and `snakemake -n source_tracking --configfile tests/falaphyl_test.yaml`.

### Task 4: QC report and decontam

**Files:**
- Create: `workflow/scripts/qc_report.R`, `workflow/scripts/decontam.R`, `workflow/rules/qc.smk`, `workflow/envs/decontam.yaml` (+ pin), `tests/test_qc_decontam.R`

**Interfaces:**
- Config:
  ```yaml
  qc:
    rarefaction_steps: 50
  decontam:
    enabled: false
    method: prevalence        # prevalence | frequency | combined
    neg_column: neg_control   # used by prevalence
    neg_value: "yes"
    conc_column: dna_conc     # used by frequency
    threshold: 0.1
  ```
- Produces the target `qc`:
  - `data/qc/{sample}/depth_summary.tsv`: per sample, the reads, observed features and Good's coverage;
  - `data/plots/qc_{sample}/depth_histogram.svg` and `rarefaction_curves.svg`, coloured by each `group`;
  - `data/qc/{sample}/DA_filter_effect.tsv`: for every `DA_minabund × DA_minread × DA_minsample` combination, the features kept, the features collapsed into "Others", and the % of reads retained.
- Produces the target `decontam`:
  - `data/qc/{sample}/decontam_scores.tsv`, with the columns Feature, p, contaminant, prev_neg, prev_pos;
  - `data/{sample}_decontam.biom`, with the contaminants and the negative-control samples removed;
  - a matching `data/{sample}_decontam.txt`.

  The user runs the rest of the pipeline on the cleaned data by setting `mysample: {sample}_decontam`; document this.

- [ ] Write the tests:
  - `depth_summary` has 60 rows;
  - the filter-effect table has one row per combination;
  - decontam prevalence flags both planted contaminants and at most 2 other features;
  - the cleaned table has no blanks.
- [ ] Run (fail), implement, run (pass), and run `snakemake -n qc decontam --configfile tests/falaphyl_test.yaml`.

### Task 5: Composition, core microbiome and UpSet plots

**Files:**
- Create: `workflow/scripts/composition.R`, `workflow/rules/composition.smk`, `tests/test_composition.R`
- Modify: `workflow/envs/ggpubr.yaml` (add `bioconductor-complexheatmap` and `r-upsetr`; regenerate the pin)

**Interfaces:**
- Config:
  ```yaml
  composition:
    top_n: 15
    taxonomic_level: genus   # feature | phylum ... genus; parsed from the "k__;p__;...;g__" feature IDs or the biom taxonomy, else falls back to feature
    core_prevalence: 0.8
    core_detection: 0.001    # relative abundance
  ```
- Produces the target `composition`, with outputs per `group`:
  - `data/plots/composition_{sample}/stacked–{group}.svg` (per sample, faceted by group) and `stacked_mean–{group}.svg`;
  - `heatmap–{group}.svg`;
  - `data/composition/{sample}/core–{group}.tsv` (core features per group level);
  - `data/plots/composition_{sample}/upset_core–{group}.svg`.

- [ ] Write the tests:
  - the stacked plot data has at most `top_n + 1` taxa per sample, with "Other" present;
  - in every core table, the prevalence is ≥ 0.8;
  - the UpSet SVG exists.
- [ ] Run (fail), implement, run (pass), and run the dry-run.

### Task 6: Batch effects

**Files:**
- Create: `workflow/scripts/batch_effects.R`, `workflow/rules/batch.smk`, `workflow/envs/mmuphin.yaml` (+ pin), `tests/test_batch.R`

**Interfaces:**
- Config:
  ```yaml
  batch:
    column: ""        # empty = off
    correct: false    # MMUPHin::adjust_batch (opt-in); never on by default
  ```
- Produces the target `batch`:
  - `data/batch/{sample}/batch_diagnostics.tsv`, holding:
    - the `group × batch` contingency table with Fisher or chi-square p, plus Cramér's V, flagged CONFOUNDED when V > 0.5;
    - adonis2 R² and p for `batch` alone, and for `group + batch` by margin, on each distance;
  - `data/plots/batch_{sample}/PCoA_batch–{dist}.svg`;
  - when `correct: true`, `data/{sample}_batchcorrected.biom` plus its `.txt` (the user switches `mysample`, the same pattern as decontam).

  When correction is on and the batch is CONFOUNDED, the run still writes the corrected table but prints a warning to the log and the diagnostics.
- [ ] Write the tests: the diagnostics contain the CONFOUNDED flag field, the R² rows exist for the batch and group terms, and with `correct` the corrected table keeps the same dimensions and has non-negative counts.
- [ ] Run (fail), implement, run (pass), and run the dry-run.

### Task 7: Taxon association with clinical variables

**Files:**
- Create: `workflow/scripts/clinical_association.R`, `workflow/rules/clinical.smk`, `tests/test_clinical.R`
- Modify: none; it uses the DAtest env from Task 2, which now has maaslin3.

**Interfaces:**
- Config:
  ```yaml
  clinical_association:
    variables: []          # e.g. [probing_depth]; empty = off
    covariates: []         # e.g. [age, smoking]
    random_effect: ""      # e.g. subject_ID for multiple sites/visits per person
    min_prevalence: 0.1
  ```
- Produces the target `clinical`. It runs maaslin3 per variable with `fixed_effects = c(variable, covariates)`, `random_effects = random_effect`, and normalization `TSS` with `LOG` transform. Outputs:
  - `data/clinical/{sample}/{variable}_associations.tsv`, with Feature, model (abundance or prevalence), coef, stderr, pval, qval, N, N_not_zero;
  - `data/plots/clinical_{sample}/{variable}_top.svg`, a coefficient plot of the features with q < 0.25.
- [ ] Write the tests: at least 3 of the 5 planted probing-depth features have q < 0.1 in the abundance model, and both the abundance and prevalence rows are present.
- [ ] Run (fail), implement, run (pass), and run the dry-run.

### Task 8: Mixed-model alpha diversity

**Files:**
- Create: `workflow/scripts/alpha_lmm.R`, `workflow/rules/alpha_lmm.smk`, `tests/test_alpha_lmm.R`

**Interfaces:**
- Consumes: `data/alpha_div/calc_{sample}–{alpha}.txt` from the existing `alpha_div_calc` rule.
- Config:
  ```yaml
  alpha_models:            # empty = off
    - name: main
      formula: "condition + age"
      random: "subject_ID"   # empty -> lm instead of lmer
  ```
- Produces the target `alpha_lmm`:
  - `data/alpha_div/models/{sample}/{alpha}–{model}.txt`, containing the lmerTest Type III ANOVA (Satterthwaite), the fixed-effect coefficients with 95% CI, `emmeans` pairwise contrasts for factor terms (Tukey), the random-effect variance and the residual diagnostics (Shapiro p).

  Observed and Chao1 are modelled on `log1p`; this is stated in the output.
- [ ] Write the tests: the output has the ANOVA rows for `condition` and `age`; `n = 57` after the NA drop; and the `not_a_col` error.
- [ ] Run (fail), implement, run (pass), and run the dry-run.

### Task 9: NetCoMi networks and group comparison

**Files:**
- Create: `workflow/scripts/netcomi.R`, `workflow/rules/netcomi.smk`, `workflow/envs/netcomi.yaml` (+ `post-deploy.sh` pinning NetCoMi, SpiecEasi and SPRING SHAs, + pin), `tests/test_netcomi.R`

**Interfaces:**
- Config:
  ```yaml
  netcomi:
    enabled: false
    method: spieceasi        # spieceasi | sparcc | spring | pearson (on CLR)
    compare: true            # netCompare between each pair of levels of each `group`
    permutations: 100        # 0 = no permutation tests (fast)
    top_features: 50
  ```
- Produces the target `netcomi`:
  - `data/network_netcomi/{sample}/{group}–{level}–edges.tsv`;
  - `.../{group}–{levelA}_vs_{levelB}–netCompare.txt`, with global measures, Jaccard for hubs/centralities and adjusted Rand index;
  - `data/plots/netcomi_{sample}/{group}–{levelA}_vs_{levelB}.svg`.

  Hubs are labelled as "putative hubs".
- [ ] Write the tests (with `permutations: 0`, `method: pearson`, for speed): an edges table per level, and a netCompare file containing `Adjusted Rand index`.
- [ ] Run (fail), implement, run (pass), and run the dry-run.

### Task 10: SIAMCAT machine learning

**Files:**
- Create: `workflow/scripts/siamcat.R`, `workflow/rules/siamcat.smk`, `workflow/envs/siamcat.yaml` (+ pin), `tests/test_siamcat.R`

**Interfaces:**
- Config:
  ```yaml
  siamcat:
    label_column: ""         # empty = off
    case: ""                 # level treated as case
    control: ""              # level(s), comma-separated
    method: lasso            # lasso | enet | ridge | randomForest
    folds: 5
    resample: 3
    block_column: ""         # e.g. subject_ID: all samples of a subject stay in the same fold
  ```
- Produces the target `siamcat`:
  - `data/siamcat/{sample}/{label}–{method}_performance.tsv`, with AUROC and 95% CI and AUPRC;
  - `.../{label}–{method}_features.tsv`, the model weights;
  - `data/plots/siamcat_{sample}/{label}–{method}_eval.svg` and `_interpretation.svg` (SIAMCAT built-ins).

  The script normalizes with `log.std`, filters by abundance inside SIAMCAT, and uses `create.data.split(..., inseparable = block_column)`. Feature selection happens inside the CV only.
- [ ] Write the tests:
  - with `condition` B vs A, the AUROC is > 0.7;
  - with `block_column: subject_ID`, no subject appears in both the train and test folds (check the `data_split`);
  - the performance file has an AUROC row.
- [ ] Run (fail), implement, run (pass), and run the dry-run.

### Task 11: Integration, docs and full-DAG check

**Files:**
- Modify: `workflow/snakefile` (includes; `rule all` unchanged), `workflow/build.snakefile` (env rules for every new env), `start.sh` (the example command lists the new targets), `README.md` (one section per module, with config keys, outputs and caveats: CCA on compositional data, source tracking ≠ transmission, batch correction when confounded, decontam needs blanks), `data/falaphyl.yaml` (all blocks present and off), `CITATION.cff` (new package citations)

- [ ] Run `snakemake -n alpha beta breakdown network diff paired_alpha paired_beta paired_diff --configfile data/falaphyl.yaml` on the shipped config. The DAG should resolve exactly as on master: compare the job counts with a master run (this is Global Constraint 1).
- [ ] Run the same dry-run with all new targets against `tests/falaphyl_test.yaml`. The DAG should resolve.
- [ ] Run `Rscript tests/run_all.R`. Every file should PASS.
- [ ] Optional, long: build the Docker image with `docker build -f .build.dockerfile` from the local branch (the Dockerfile clones GitHub, so for a local test temporarily `COPY .` instead) and run the test config end to end.
