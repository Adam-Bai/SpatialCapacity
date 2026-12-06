# SpatialTranscriptomicsViz

Python and R visualization for spatial transcriptomics, spatial domain identification, molecular analysis, and publication figures.

![Synthetic demonstration: ARI boxplot, capacity response curve and spatial reference domains](visualization/examples/preview.webp)

*Actual outputs from the Python plotting script, using synthetic 20-domain demonstration data. Left: ARI boxplot; center: capacity response; right: spatial reference domains. These are not biological or benchmark results.*

## Quick start

Ubuntu with Python 3 and R:

```bash
git clone https://github.com/Adam-Bai/SpatialTranscriptomicsViz.git
cd SpatialTranscriptomicsViz/visualization
bash install.sh
bash run_v3.sh --demo pdf,svg
```

For your own results, place the relevant CSV tables in an input directory:

```bash
bash run_v3.sh source_data/BRCA20 output/BRCA20 pdf,svg
```

Open the output directory's `index.html` to browse generated figures. PDF/SVG are suitable for editing; PNG/TIFF are exported at 600 DPI. Some dense spatial layers are rasterized.

## Figure gallery and scripts

| Category | Figures | Scripts |
|---|---|---|
| Benchmark | Boxplots, raincloud plots, performance heatmaps, paired comparisons, rankings, Pareto fronts, ablations | [Python](visualization/scripts/plot_python.py), [R](visualization/scripts/plot_R.R), [benchmark](visualization/advanced/benchmark.py) |
| Spatial organization | Reference/prediction maps, registered H&E overlays, ROI, errors, graph boundaries, UMAP | [spatial](visualization/advanced/spatial.py), [Python](visualization/scripts/plot_python.py) |
| Gene expression | Marker dot plots, expression heatmaps, spatial gene atlas, spatial gradients, stacked violins | [profiles](visualization/advanced/profiles.py), [R](visualization/scripts/plot_R.R) |
| Molecular biology | Volcano, enrichment, GSEA running-score plots, gene networks, ligand–receptor matrices, chord plots, UpSet | [biology](visualization/advanced/biology.py), [R](visualization/scripts/plot_R.R), [advanced R](visualization/advanced/plot_R.R) |
| Capacity and evidence | Capacity maps, allocation trajectories, dimension support, ternary evidence, conflict maps, pair corrections, theory plots | [mechanism](visualization/advanced/mechanism.py) |
| Spatial QC | Domain imbalance, UMI, graph degree, mixing, Moran I | [spatial QC](visualization/workflow/spatial_qc.py) |
| Publication layout | Vector PDF panel composition | [assembly](visualization/workflow/assemble.py) |

[Complete figure catalog (script → inputs → outputs)](visualization/FIGURE_INDEX.md) · [Input table catalog](visualization/DATA_INDEX.md)

## Color palettes

![Shared model and categorical palettes](visualization/examples/palette.svg)

Both languages use the shared [palette configuration](visualization/config/palette.json). Larger domain sets use a high-distinction palette; categorical colors are not guaranteed to be distinguishable under every form of color vision deficiency.

## Data and analysis

- [Usage and installation](visualization/README.md)
- [AnnData and standard Visium adapters](visualization/adapters/README.md)
- [Marker summaries, paired donor differential expression, ORA and spatial variation](visualization/analysis/README.md)
- [PDF assembly](visualization/workflow/README.md)
- [CSV templates](visualization/source_data/templates)

The preview above was rendered with the basic Python script (26 panels generated in the local synthetic test). Full Ubuntu validation of the advanced Python and R workflow remains pending. GSEA and ligand–receptor figures require supplied analysis results.

## SpatialCapacity research records

Pilot experiments on adaptive discriminative capacity for spatial transcriptomics domain identification.

The BRCA1 experiments use the 10x Visium Human Breast Cancer, Block A Section 1 benchmark with 20 reference regions. They ask how to allocate a shared coordinate budget across mixture components, how to choose a candidate using split-molecule evidence, and how coordinate supports affect the outcome of expectation–maximization.

- [BRCA1 pilot experiment records (E52–E56)](experiments/BRCA1-E52-E56.md)
- [Experiment results ZIP](experiments/BRCA1-E52-E56-results.zip)
- [Original Python scripts ZIP](experiments/SpatialCapacity_E52-E56_source.zip)

The scripts use BRCA1 inputs and earlier intermediate outputs. The aggregate results archive provides the reported tables. A full rerun requires the input and intermediate files referenced in the scripts.
