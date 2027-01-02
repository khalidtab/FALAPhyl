{{ snakemake.wildcards.sample }} –  differential abundance.

Each method has a short code. It is in the name of the method's result table and in the labels of the plots. The most used codes are explained here. The file data/falaphyl.yaml lists all of them, and the DAtest page (https://github.com/Russel88/DAtest/wiki/Methods) describes DAtest's own methods.

Methods of DAtest:

- wil: Wilcoxon rank-sum test on the relative abundances
- ttt: Welch's t-test on the relative abundances. Other versions: ltt takes the logarithm of the counts before it computes the relative abundances, and ltt2 after that; ttr uses the ranks of the taxa in each sample, tta additive log-ratios (ALR) and ttc centred log-ratios (CLR)
- lli: LIMMA (linear models). It takes the logarithm of the counts before it computes the relative abundances. Other versions: lli2 takes it after that, lia uses ALR and lic uses CLR
- vli: LIMMA with the voom transformation, normalized with the trimmed mean of M-values (TMM)
- ds2: DESeq2, negative binomial, normalized with relative log expression (RLE); the geometric means are computed from the reads above 0, for tables with many zeros
- ds2x: DESeq2 with its default normalization (RLE)
- erq: edgeR, negative binomial with a quasi-likelihood test, normalized with TMM. erq2: the same, normalized with RLE
- neb: negative binomial regression. poi: Poisson regression. Both take the reads per sample into account (offset)
- msf: metagenomeSeq, zero-inflated log-normal model. zig: metagenomeSeq, zero-inflated Gaussian model. Both are normalized with cumulative sum scaling (CSS)
- per: permutation test on the relative abundances

Methods that FALAPhyl adds:

- abc2: ANCOM-BC2. abc2r: the same, with p = 1 for the taxa that fail its sensitivity analysis for the pseudo-count
- lin: LinDA, linear models on CLR with a correction for their bias. A zero has no logarithm, so a small number takes its place: 0.5, or, when the reads differ between the groups, a number in proportion to the sample's reads. 0.5 is a larger share of a sample with few reads, so rare taxa would seem more common in the group with fewer reads
- ma3a: MaAsLin 3, abundance in the samples that have the taxon. ma3p: MaAsLin 3, presence or absence of the taxon
- zic: ZicoSeq, permutation test
- adxs: ALDEx2 with a scale model, which allows for a difference in microbial load that the reads cannot show
- CPLM: compound Poisson model of Tweedieverse. ZICP, ZSCP and ZACP: its versions for tables with many zeros (zero-inflated, zero-squeezed and zero-adjusted)

A method that cannot be scored in a comparison is left out of its ranking. The plots (AUC, FDR, Power and Score) and the table of Dunn's test name it, with the reason.

In most tables, pval.adj is the p-value after the correction for the number of taxa, and ordering names the group with more of the taxon: B>A means more in B.

In paired_diff, the spike-in shuffles the group labels within subjects (subjectID), and each method tests the real data with the subject taken into account in the way the method allows: a paired test (wil is then the signed-rank test, and ttt the paired t-test), a random effect, a block, a fixed term or a permutation stratum. paired_design.txt lists the samples each comparison uses. In the paired tables of ttt, wil, per, ltt, ltt2, ttr and sam, log2FC is the log2 of the mean ratio of the pairs. A few pairs with a large ratio pull it up, so log2FC and ordering lean towards the second group of the comparison: compare the relative abundances of the two groups before you report a direction.
