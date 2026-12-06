# Figure catalog

[Overview](README.md) · [Input data](DATA_INDEX.md) · [Example figures](examples/README.md)

![Selected Python figure outputs](examples/preview.webp)

*Examples use synthetic data. DS/S denotes dataset/sample, M denotes metric. Spatial comparisons use the prespecified seed 0 by default.*

## Statistical and benchmark figures

| Script | Figures | Input | Output prefix |
|---|---|---|---|
| [plot_python.py](scripts/plot_python.py) | ARI/NMI boxplot with slice points, performance heatmap, paired comparison, runtime scatter, seed stability | metrics.csv | benchmark_M, heatmap_M, paired_M, runtime_accuracy, seed_stability |
| [plot_python.py](scripts/plot_python.py) | Capacity response, budget/runtime tradeoff, ablation | budget.csv, ablation.csv | capacity_curve_DS, budget_tradeoff_DS, ablation_DS |
| [plot_R.R](scripts/plot_R.R) | Dataset-faceted ARI/NMI boxplot and raincloud | metrics.csv | r_box_M, r_raincloud_M |
| [benchmark.py](advanced/benchmark.py) | Mean rank across complete paired slices, paired gain heatmap (ARI/NMI/MacroF1/RareF1/BoundaryF1) | metrics.csv | rank_M__DS, paired_delta_M__DS |
| [benchmark.py](advanced/benchmark.py) | Runtime/memory/dimension Pareto, equal-budget comparison | metrics.csv, budget.csv | pareto_seconds_, pareto_memory_gb_, pareto_mean_dim_, equal_budget_ |
| [benchmark.py](advanced/benchmark.py) | Perturbation response, sensitivity heatmap, forest plot of supplied effects, class recall/F1 and rare-class gains | robustness.csv, sensitivity.csv, effects.csv, class_metrics.csv | robustness_, sensitivity_, forest_, class_recall_, class_f1_, rare_gain_ |

## Spatial organization

| Script | Figures | Input | Output prefix |
|---|---|---|---|
| [plot_python.py](scripts/plot_python.py) | Reference domain map, categorical legend, continuous capacity/entropy/UMI/RNA/histology/spatial evidence maps | spots.csv | reference_, domain_legend_, capacity_map_, entropy_map_, umi_map_, RNA_map_, Histology_map_, Spatial_map_ |
| [plot_python.py](scripts/plot_python.py) | Multi-method spatial comparison, mismatch map, matched recall and confusion matrix | spots.csv, predictions.csv | spatial_comparison_, error_map_, rare_recall_, confusion_ |
| [plot_python.py](scripts/plot_python.py) | Precomputed UMAP | spots.csv, embedding.csv | embedding_ |
| [spatial.py](advanced/spatial.py) | Registered H&E reference/prediction overlays and ROI | spots.csv, images.csv, predictions.csv, rois.csv | he_reference_, he_prediction_, roi_ |
| [spatial.py](advanced/spatial.py) | Single-gene spatial expression, graph-boundary disagreements, supplied neighborhood enrichment | spots.csv, gene_spatial.csv, predictions.csv, spatial_edges.csv, neighborhood.csv | gene_map_, graph_boundary_, neighborhood_ |

## Capacity and evidence

| Script | Figures | Input | Output prefix |
|---|---|---|---|
| [plot_python.py](scripts/plot_python.py), [plot_R.R](scripts/plot_R.R) | Domain capacity boxplot/violin, capacity–entropy density | spots.csv | domain_capacity_, r_capacity_violin_, capacity_entropy_ |
| [mechanism.py](advanced/mechanism.py) | 3D capacity landscape, ternary evidence, conflict map | spots.csv | capacity_landscape_, evidence_ternary_, conflict_map_ |
| [mechanism.py](advanced/mechanism.py) | Capacity trajectory, step matrix, stacked allocation, coordinate support | capacity_trace.csv, dimension_support.csv | capacity_trace_, capacity_step_matrix_, capacity_allocation_, support_matrix_ |
| [mechanism.py](advanced/mechanism.py) | Pair correction decomposition, net corrections, convergence, theory parity and residuals | pair_audit.csv, optimization.csv, theory.csv | pair_decomposition_, net_pairs_, optimization_, theory_fit_, theory_residual_ |

The 3D capacity landscape is not physical tissue topography. Ternary evidence requires comparable nonnegative scores.

## Gene expression and molecular biology

| Script | Figures | Input | Output prefix |
|---|---|---|---|
| [plot_R.R](scripts/plot_R.R) | Marker dot plot and clustered heatmap | markers.csv | r_marker_dot, r_marker_heatmap |
| [plot_R.R](scripts/plot_R.R) | Volcano, enrichment dot plot, alluvial, chord, UpSet | de.csv, enrichment.csv, transitions.csv, gene_sets.csv | r_volcano, r_enrichment, r_alluvial, r_chord, r_upset |
| [plot_R.R (advanced)](advanced/plot_R.R) | Annotated and circular heatmaps, pathway-score distributions, correlations | markers.csv + domain_annotations.csv, pathway_scores.csv, correlations.csv | r_annotated_heatmap, r_circular_heatmap, r_pathway_distributions, r_correlation |
| [profiles.py](advanced/profiles.py) | Multi-gene spatial atlas (12 genes/page), domain expression matrix, nonzero-fraction dot plot | spots.csv, gene_spatial.csv | gene_atlas_, gene_domain_matrix_, gene_domain_dot_ |
| [profiles.py](advanced/profiles.py) | Prespecified spatial axis map, capacity/evidence/gene profiles | spots.csv, spatial_axis.csv, optional gene_spatial.csv | axis_map_, axis_profile_ |
| [profiles.py](advanced/profiles.py) | Stacked expression violin plots (8 genes/page) | expression_distribution.csv | stacked_expression_violin_ |
| [biology.py](advanced/biology.py) | GSEA running score and hits, composition, gene–term network, ligand–receptor matrix | gsea_curve.csv, composition.csv, gene_network.csv, ligand_receptor.csv | gsea_, composition_, gene_term_network, ligand_receptor_ |

## Spatial quality control

| Script | Figures | Input | Output prefix |
|---|---|---|---|
| [spatial_qc.py](workflow/spatial_qc.py) | Domain counts, Lorenz curve, UMI/gene count/mitochondrial fraction/capacity distributions, UMI–capacity density | spots.csv | class_size_, class_lorenz_, qc_distribution_, qc_umi_capacity_ |
| [spatial_qc.py](workflow/spatial_qc.py) | Graph degree distribution and map, domain mixing, homophily, descriptive Moran's I | spots.csv, spatial_edges.csv | graph_degree_, graph_degree_map_, graph_domain_mixing_, graph_domain_homophily_, moran_ |
| [spatial_qc.py](workflow/spatial_qc.py) | Domain complexity statistics and raw-label metric recheck | spots.csv, predictions.csv, optional metrics.csv | slice_qc.csv, moran_descriptive.csv, metric_recheck.csv |

## Molecular analysis

| Script | Analysis | Outputs |
|---|---|---|
| [export_counts.py](analysis/export_counts.py) | Descriptive marker summaries and paired donor pseudobulk | markers.csv, pseudobulk_counts.csv, pseudobulk_samples.csv |
| [paired_de.R](analysis/paired_de.R) | Paired donor edgeR differential expression | de.csv, tested_genes.csv |
| [ora.py](analysis/ora.py) | Over-representation analysis with explicit GMT and tested background | enrichment.csv, ora_all_tested.csv |
| [spatial_variation.py](analysis/spatial_variation.py) | Within-slice Moran's I permutation test | svg_moran_DS__S.pdf/svg, spatial_variation.csv |

See [analysis methods and commands](analysis/README.md) for statistical assumptions.

## Import and publication layout

| Script | Purpose |
|---|---|
| [prepare_h5ad.py](adapters/prepare_h5ad.py) | Export specified AnnData fields, genes, predictions, and graph |
| [prepare_visium.py](adapters/prepare_visium.py) | Match Space Ranger coordinates and metadata; scale image coordinates |
| [audit.py](workflow/audit.py) | Validate supplied input tables |
| [assemble.py](workflow/assemble.py) | Combine single-page PDFs with explicit millimeter layout and panel labels |
| [gallery.py](workflow/gallery.py) | Generate the HTML figure gallery |

See [data import](adapters/README.md) and [figure assembly](workflow/README.md).

## Extended spatial omics figures

| Research area | Figures | Input | Output prefix | Script |
|---|---|---|---|---|
| Spatial communication | Ligand–receptor spatial arrows | communication_edges.csv + spots.csv | communication_map_ | [networks.py](advanced/networks.py) |
| Gene coexpression | Weighted signed undirected gene network | coexpression_edges.csv | coexpression_edges_ | [networks.py](advanced/networks.py) |
| Regulons | Directed transcription-factor–target network | regulon_edges.csv | regulon_edges_ | [networks.py](advanced/networks.py) |
| Multimodal neighbors | WNN spatial edge maps, one per modality | wnn_edges.csv + spots.csv | wnn_map_ | [networks.py](advanced/networks.py) |
| Pseudotime | Spatial and embedding pseudotime maps | pseudotime.csv + spots.csv and/or embedding.csv | pseudotime_spatial_, pseudotime_embedding_ | [trajectories.py](advanced/trajectories.py) |
| Trajectories | Supplied branching paths over spatial/embedding coordinates | trajectory_nodes.csv + trajectory_edges.csv | trajectory_ | [trajectories.py](advanced/trajectories.py) |
| RNA velocity | Vector arrows and regular-grid streamlines | velocity.csv and/or velocity_grid.csv | velocity_, velocity_stream_ | [trajectories.py](advanced/trajectories.py) |
| Deconvolution | Spatial composition pies, dominant type, fraction atlas | deconvolution.csv + spots.csv | deconvolution_pies_, deconvolution_dominant_, deconvolution_atlas_ | [anatomy.py](advanced/anatomy.py) |
| Serial sections | Registered 3D point cloud and orthogonal projections | registered_sections.csv | serial_sections_3d_, serial_section_projections_ | [anatomy.py](advanced/anatomy.py) |
| Multiscale anatomy | Supplied polygon outlines by resolution level | contours.csv | multiscale_contours_ | [anatomy.py](advanced/anatomy.py) |
| Pathway hierarchy | Supplied rooted term hierarchy, score-colored nodes | enrichment_tree.csv | enrichment_tree_ | [enrichment.py](advanced/enrichment.py) |
| Pathway distributions | Ridge densities of supplied pathway scores | pathway_scores.csv | pathway_ridges__ | [enrichment.py](advanced/enrichment.py) |

These panels visualize supplied estimates and geometry. They do not infer cell communication, gene regulatory networks, pseudotime, RNA velocity, deconvolution, registration, or ontology relationships. See [extended figure inputs and usage](advanced/EXTENDED_FIGURES.md).
