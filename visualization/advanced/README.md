# Advanced visualization

[Overview](../README.md) · [Figure catalog](../FIGURE_INDEX.md) · [Input data](../DATA_INDEX.md)

| Module | Figures |
|---|---|
| [benchmark.py](benchmark.py) | Ranking, paired gains, Pareto fronts, robustness, sensitivity, rare-domain analysis |
| [spatial.py](spatial.py) | H&E overlays, ROI, gene expression, graph boundaries, neighborhood enrichment |
| [mechanism.py](mechanism.py) | Capacity allocation, coordinate support, evidence conflict, pair corrections, optimization |
| [profiles.py](profiles.py) | Gene atlas, expression matrix, spatial gradients, stacked violins |
| [biology.py](biology.py) | GSEA curves, composition, gene networks, ligand–receptor matrices |
| [plot_R.R](plot_R.R) | Annotated and circular heatmaps, pathway distributions, correlations |
| [networks.py](networks.py) | Spatial communication, coexpression, regulon and WNN networks |
| [trajectories.py](trajectories.py) | Pseudotime, trajectory paths, velocity vectors and streamlines |
| [anatomy.py](anatomy.py) | Deconvolution pies, 3D registered sections, multiscale contours |
| [enrichment.py](enrichment.py) | Pathway ridges and supplied term trees |

## Usage

From the visualization directory:

~~~bash
python advanced/run.py --input source_data/MyDataset --output output/advanced --formats pdf,svg
Rscript advanced/plot_R.R source_data/MyDataset output/advanced_R config/palette.json --formats=pdf,svg
~~~

See the figure catalog for each module's inputs and output filenames. H&E requires registered coordinates. Graph boundaries are edge disagreements rather than physical contours. Ternary evidence requires comparable nonnegative scores. GSEA and ligand–receptor panels use supplied analysis results.

[Extended figures: exact input columns, units and examples](EXTENDED_FIGURES.md).
