# SpatialTranscriptomicsViz

A Python and R visualization toolkit for spatial transcriptomics, spatial domain identification, molecular analysis, and publication-ready figures.

## Visualization

| Category | Figures |
|---|---|
| Spatial organization | H&E overlays, spatial domains, tissue boundaries, local regions and gene expression maps |
| Benchmarking | Boxplots, raincloud plots, performance heatmaps, paired comparisons and Pareto fronts |
| Molecular biology | Marker plots, annotated heatmaps, volcano plots, enrichment and GSEA plots |
| Spatial mechanisms | Capacity allocation, multimodal evidence, spatial gradients and graph statistics |
| Publication figures | Multi-panel PDF composition and shared color palettes |

[Usage and installation](visualization/README.md) · [Figure catalog](visualization/FIGURE_INDEX.md) · [Input data](visualization/DATA_INDEX.md) · [Molecular analysis](visualization/analysis/README.md)

## SpatialCapacity research records

Pilot experiments on adaptive discriminative capacity for spatial transcriptomics domain identification.

The BRCA1 experiments use the 10x Visium Human Breast Cancer, Block A Section 1 benchmark with 20 reference regions. They ask how to allocate a shared coordinate budget across mixture components, how to choose a candidate using split-molecule evidence, and how coordinate supports affect the outcome of expectation–maximization.

- [BRCA1 pilot experiment records (E52–E56)](experiments/BRCA1-E52-E56.md)
- [Experiment results ZIP](experiments/BRCA1-E52-E56-results.zip)
- [Original Python scripts ZIP](experiments/SpatialCapacity_E52-E56_source.zip)

The scripts use BRCA1 inputs and earlier intermediate outputs. The aggregate results archive provides the reported tables. A full rerun requires the input and intermediate files referenced in the scripts.
