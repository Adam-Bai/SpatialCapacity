# BRCA1 pilot experiments

These records summarize the experimental protocols and aggregate results for runs E52–E56 on one breast cancer section. BRCA1 is a shorthand for the [10x Visium Human Breast Cancer, Block A Section 1](https://www.10xgenomics.com/datasets/human-breast-cancer-block-a-section-1-1-standard-1-0-0) sample, with 3,798 spots and 20 histology-based reference regions. The random seeds are algorithmic replicates on the same section.

## E52 — Molecular split and candidate selection

Integer UMI counts were split by molecule with probabilities 0.50, 0.25 and 0.25 into sets A, B and C. A fit candidate partitions, B supplied candidate scores, and C was used to audit those scores. The splits share the same tissue and spatial coordinates. The E54 run record gives A, B and C totals of 41,426,692, 20,714,583 and 20,711,017 UMIs.

| Method | Mean adjusted Rand index |
| --- | ---: |
| Uniform8 | 0.58044 |
| Full32 | 0.58422 |
| Dynamic8 | 0.62350 |
| A_Medoid | 0.62861 |
| B_MCC | 0.60988 |
| B_RNA | 0.63346 |
| B_Multi | 0.59236 |

The B_RNA choice lost a cluster in at least one run. Correlation with the reference ARI was measured across candidate partitions within each seed.

## E53 — Continuous RNA relation evidence

For a candidate partition, the scoring rule measures the Pearson correlation over unordered pairs of distinct spots between the predicted co-clustering indicator and the continuous inner product of B-split expression features. The table reports mean within-seed Spearman correlations across candidate scores.

| Score | With ARI, all candidates | With ARI, 20 clusters in both outputs | Between B and C, all candidates |
| --- | ---: | ---: | ---: |
| CountUMI | -0.29356 | -0.15975 | 0.98652 |
| CountSpot | -0.27083 | -0.24175 | 0.96814 |
| B_MCC | 0.00000 | 0.14378 | 0.52674 |
| A_Medoid | 0.26181 | 0.61297 | — |
| B_RNA | 0.38146 | 0.46526 | 0.54713 |
| KernelMulti | 0.74254 | 0.80806 | 0.97794 |
| KernelRNA | 0.82899 | 0.88838 | 0.98908 |

The kernel-selected candidate preserving all 20 clusters scored 0.63177 ARI at a weighted dimension of 10.455. The retrospectively matched fixed-capacity result was 0.58133 at a weighted dimension of 10.333. The consensus-selected 20-cluster result scored 0.63317 at 10.459.

## E54 — Capacity transfer search

Local and random search shared a fixed coordinate budget of 160 and an allowance of 60 candidate fits per seed. Both required 20 nonempty clusters in the raw and reference-fused outputs. Search used the B kernel, and the C kernel audited the selected partitions.

| Candidate | Mean ARI | Mean B kernel | Mean C kernel |
| --- | ---: | ---: | ---: |
| Starting candidate | 0.63177 | 0.29984 | 0.29905 |
| Cold refit at final capacities | 0.62858 | 0.29860 | 0.29778 |
| Random search | 0.63211 | 0.30015 | 0.29920 |
| Local search | 0.63326 | 0.30052 | 0.29968 |
| Oracle over visited candidates | 0.63497 | 0.29845 | 0.29783 |

The oracle used pathology annotations for retrospective selection. Local search gained 0.00149 ARI over its start and 0.00115 over random search.

## E55 — Capacity schedules and terminal posteriors

The original, reversed and shuffled schedules reordered the same first 63 capacity vectors. Their 64th capacity vector and subsequent 128 updates were held fixed. A cold restart went directly to the terminal capacities.

| Schedule | Mean ARI at 64 updates | Mean ARI at 192 updates | Aligned posterior L1 distance at 192 updates |
| --- | ---: | ---: | ---: |
| Native / Replay | 0.623497 | 0.623497 | 0.000000 |
| ColdFinal | 0.620153 | 0.620153 | 0.052000 |
| Reverse | 0.619279 | 0.623204 | 0.042558 |
| Shuffle2 | 0.623188 | 0.623222 | 0.030106 |
| UniformThenFinal | 0.619605 | 0.619605 | 0.058385 |

Posterior distances were measured relative to the native schedule after aligning component labels. Three direct two-update order comparisons gave 0.086231, 0.047100 and 0.039964.

## E56 — Fixed-support audit

Five terminal supports were crossed with five initial posteriors for each of three seeds. The 75 fixed-support fits converged. The audit recorded 150 comparisons between fits using the same support and 126 interpolation starts, with a common endpoint within each tested support. The spectral radius ranged from 0.646456 to 0.876750 in 21 local Jacobian audits. These observations apply to the tested starts and interpolation paths.

| Terminal schedule | Mean support Jaccard similarity | Mean symmetric difference in support entries |
| --- | ---: | ---: |
| Native | 1.00000 | 0.00 |
| ColdFinal | 0.98349 | 2.67 |
| Reverse | 0.98763 | 2.00 |
| Shuffle2 | 0.99172 | 1.33 |
| UniformThenFinal | 0.95969 | 6.67 |

The archived E52–E56 summaries are the source of the tables. The original scripts and per-seed run outputs are required to rerun the training experiments.
