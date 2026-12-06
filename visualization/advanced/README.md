# SpatialCapacity Figures v0.2 — advanced modules

Adds modular Python and R panels to the original v0.1 toolkit. No model training or biological inference is performed. All original scripts remain available.

## Quick start (Ubuntu)

From visualization:
- bash install.sh
- bash run_v2.sh --demo pdf
- bash run_v2.sh source_data/BRCA20 output/BRCA20 pdf,svg
- bash run_v2.sh source_data/MouseBrain52 output/MouseBrain52 pdf,svg,png

The small Synthetic20 test fixture is explicitly synthetic. It tests interfaces, not scientific hypotheses. Each output directory contains a manifest with produced panels and missing optional inputs. Never copy the header-only templates as actual populated tables: absent tables are skipped, empty/malformed tables are rejected.

## New inputs (CSV; header templates in source_data/templates)
All spatial tables use identical dataset/sample/spot_id keys and the same coordinates. The legacy tables remain unchanged. New optional spots column: conflict (computed by algorithm). Optional metrics columns: MacroF1,RareF1,BoundaryF1,seconds,memory_gb,mean_dim.

| Table | Meaning |
|---|---|
| images | Registered downsampled H&E image relative to input directory. x/y must already be pixels on that exact image; no automatic registration or scale inference. |
| rois | Prespecified ROI bounding box in same coordinate units as spots. |
| gene_spatial | Supplied expression value for every spot per gene, including zeros. |
| spatial_edges | Undirected graph, one row per edge, no duplicate edges or self loops. Boundary F1 is graph-edge based on labeled endpoints; not physical contour F1. |
| neighborhood | Precomputed neighborhood enrichment z-score per ordered domain pair. |
| capacity_trace | Actual allocated capacity per component and optimization step. |
| dimension_support | Explicit latent coordinate support/weight in [0,1]. Component does not mean biological domain unless justified. |
| pair_audit | Actual GoodMerge, GoodSplit, BadMerge, BadSplit counts per step; do not substitute cumulative counts for incremental counts. |
| optimization | Recorded optimization objective by method/iteration. |
| theory | Observed and predicted values, defined by the researcher; no fitting is performed. |
| robustness | Matched sample/method perturbation level, ARI/NMI. Use consistent perturbation units. |
| sensitivity | Two numerical hyperparameters with observed ARI; not a hyperparameter selection mechanism. |
| effects | Supplied effect and interval for an independent analysis unit, plus contrast; no confidence interval estimation. |
| class_metrics | Reference class size, recall, F1 per method on same labeled spots. |
| gsea_curve | Rank, actual running enrichment score and hit flag (0/1) per term. |
| composition | Fractions sum to one per group; define denominator in methods. |
| gene_network | Precomputed term-gene membership or association, with weight. |
| ligand_receptor | Precomputed sender/receiver, ligand/receptor and score; does not establish physical interactions. |
| domain_annotations | Capacity, spot count and family per domain, matching marker table. |
| pathway_scores | Supplied pathway score per term and analysis unit. |
| correlations | Precomputed correlation coefficient per feature pair. |

## Panels added
- Advanced benchmark: mean rank, paired delta matrix, runtime/memory/dimension Pareto fronts, equal-budget paired curves, perturbation response (ARI and NMI), parameter phase map, supplied-effect forest, class recall/F1 matrices and rare-class gains.
- Spatial: registered H&E with reference and prediction overlays, ROI comparisons, gene maps, graph-boundary disagreements plus F1 CSV, supplied neighborhood enrichment.
- Mechanisms: 3-D capacity landscape (not tissue topography), ternary evidence proportions (requires nonnegative comparable scores), conflict map, capacity trajectory, step heatmap, stacked allocation flow, latent-coordinate support, pair correction decomposition and net correction, optimization trajectory, theory parity and residuals.
- Molecular: GSEA running score and hit track, composition, term–gene network, ligand/receptor matrix, R annotated marker heatmap, circular heatmap, pathway-score distributions, correlation matrix.

## Limits
- Multiple dataset-specific outputs are variations of a plot family, not distinct scientific findings.
- Graph boundary requires explicit edges; registered image coordinates and image orientation must be checked independently. No full-resolution H&E registration, physical scale bar, or contour segmentation.
- R and Python runtime tests must be run on Ubuntu. The v0.2 source is prepared for the existing dependency list; no additional packages are needed beyond v0.1 (including Glasbey).
- The plotting scripts do not perform DE, enrichment, communication inference, confidence-interval estimation or automatic manuscript-wide panel selection. No 60-type completion or journal acceptance claim is made.
