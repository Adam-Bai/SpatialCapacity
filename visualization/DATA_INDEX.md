# Input data catalog

[Overview](README.md) · [Figure catalog](FIGURE_INDEX.md) · [CSV templates](source_data/templates)

Place the relevant CSV files in a single analysis directory. The templates define column names; they contain no observations. Missing optional tables are skipped, while malformed or empty supplied tables are rejected.

## Benchmark and spatial data

| Input | Observation | Figures / consumer |
|---|---|---|
| metrics.csv | Dataset, slice, method, seed | Boxplot, raincloud, ranking, heatmap, paired gain, stability, Pareto; metric recheck |
| spots.csv | One spot | Spatial maps, capacity, entropy, UMI, evidence, QC |
| predictions.csv | Spot, method, seed | Spatial comparison, errors, confusion, H&E overlay, graph boundaries |
| embedding.csv | Precomputed 2D spot coordinates | UMAP display |
| budget.csv | Slice, arm, budget | Capacity response, runtime tradeoff, equal-budget comparisons |
| ablation.csv | Slice, arm | Ablation |
| robustness.csv | Method, perturbation, level | Robustness response |
| sensitivity.csv | Two numerical parameters | Sensitivity heatmap |
| effects.csv | Contrast, analysis unit, effect and interval | Forest plot |
| class_metrics.csv | Domain, method, size, recall, F1 | Class matrix, rare-class gain |
| images.csv | Registered relative image path per slice | H&E overlays and ROI background |
| rois.csv | Prespecified ROI rectangle | Local comparison |
| spatial_edges.csv | Unique undirected edge | Graph boundaries, degree, mixing, Moran's I |
| neighborhood.csv | Domain pair and supplied z-score | Neighborhood enrichment |

## Mechanism data

| Input | Observation | Figures |
|---|---|---|
| capacity_trace.csv | Step and component capacity | Allocation trajectory, step heatmap, stacked allocation |
| dimension_support.csv | Component and coordinate support in [0,1] | Coordinate support matrix |
| pair_audit.csv | Step and four actual pair correction counts | Pair decomposition and net correction |
| optimization.csv | Method, step, objective | Convergence |
| theory.csv | Predicted and observed pair | Parity and residuals |
| spatial_axis.csv | Prespecified axis, spot and distance | Axis map and spatial gradient |

## Molecular data

| Input | Observation | Figures |
|---|---|---|
| markers.csv | Domain, gene, mean expression, nonzero fraction | Marker dot plot, clustered heatmap |
| de.csv | Gene in one defined contrast | Volcano |
| enrichment.csv | Term in one defined analysis | Enrichment dot plot |
| transitions.csv | Reference/predicted cross-count | Alluvial and chord |
| gene_sets.csv | Gene membership in a set | UpSet |
| gene_spatial.csv | Slice, spot, gene, expression | Gene maps, atlas, expression matrix, axis profiles |
| gsea_curve.csv | Term, rank, running score, hit | GSEA |
| composition.csv | Group, category, fraction | Stacked composition |
| gene_network.csv | Term, gene, weight | Gene–term network |
| ligand_receptor.csv | Sender, receiver, ligand, receptor, score | Ligand–receptor matrix |
| domain_annotations.csv | Domain, capacity, size, family | Annotated and circular heatmaps with markers.csv |
| pathway_scores.csv | Term, analysis unit, score | Pathway-score distributions |
| correlations.csv | Feature pair and correlation | Correlation heatmap |
| expression_distribution.csv | Slice, domain, gene, observation unit, expression | Stacked violin plots |

## Analysis-derived tables

| File | Producer | Purpose |
|---|---|---|
| pseudobulk_counts.csv | export_counts.py | Raw integer counts per pseudobulk sample |
| pseudobulk_samples.csv | export_counts.py | Sample, donor, group and spot count |
| pseudobulk_qc.csv | export_counts.py | Donor eligibility |
| tested_genes.csv | paired_de.R | Exact tested universe for ORA |
| de_library_qc.csv | paired_de.R | Library size and TMM normalization |
| ora_all_tested.csv | ora.py | All eligible pathways and adjusted P values |
| spatial_variation.csv | spatial_variation.py | Moran's I, permutation P, BH adjustment and graph size |

The [molecular analysis guide](analysis/README.md) explains how to generate these tables and markers.csv, de.csv and enrichment.csv.

## Data requirements

- Keep dataset/sample/spot_id consistent. Preserve raw cluster labels. Coordinates are x-right, y-down, and must match the registered image.
- Optional metrics columns: seconds, memory_gb, mean_dim, MacroF1, RareF1, BoundaryF1. Optional spots columns: umi, entropy, RNA, Histology, Spatial, conflict, n_genes, mito_pct. Optional budget column: seconds.
- Capacity must be an observed allocated dimension or explicitly defined effective dimension, not a cluster identifier.
- Gene spatial tables must cover all spots per selected gene, including zeros. Record expression normalization and layer. Nonzero fraction requires a meaningful zero.
- Prespecify spatial axes and distance units. Binned medians describe trends, not significance or causality.
- Keep separate DE contrasts and enrichment analyses in separate directories. Gene ratios and composition fractions lie in [0,1]; composition sums to one per group.
- Graph boundaries describe label disagreements on edges, not physical contours. Ligand–receptor scores and pathway associations alone do not establish biological mechanisms.
- Spots, serial sections, and random seeds are not independent donors. See the [analysis guide](analysis/README.md).

## Extended figure data

| Input | Observation | Figures |
|---|---|---|
| communication_edges.csv | Directed spot pair, ligand, receptor, score | Spatial communication arrows |
| coexpression_edges.csv | Undirected gene pair, signed weight | Gene coexpression network |
| regulon_edges.csv | Regulator, target, signed weight | Regulon network |
| wnn_edges.csv | Undirected spot pair, modality, weight | WNN relation maps |
| pseudotime.csv | Spot, lineage, supplied pseudotime | Tissue and embedding pseudotime |
| trajectory_nodes.csv | Path node coordinates in spatial or embedding space | Trajectory graph |
| trajectory_edges.csv | Path node pair in matching space | Trajectory graph |
| velocity.csv | Spot coordinates and supplied vector components | Velocity arrows |
| velocity_grid.csv | Uniform rectangular grid and vector components | Velocity streamlines |
| deconvolution.csv | Spot, cell type, fraction, pie radius | Composition pies and fraction maps |
| registered_sections.csv | Registered spot x/y/z and domain | Serial-section 3D and projections |
| contours.csv | Scale level, domain, polygon, ordered vertex and x/y | Multiscale contours |
| enrichment_tree.csv | Analysis, parent term, child term, child score | Rooted term hierarchy |

The existing pathway_scores.csv also supports pathway ridge plots. Exact headers are in [CSV templates](source_data/templates); detailed geometry and units are described in [extended figures](advanced/EXTENDED_FIGURES.md).
