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

## Usage

From the visualization directory:

~~~bash
python advanced/run.py --input source_data/MyDataset --output output/advanced --formats pdf,svg
Rscript advanced/plot_R.R source_data/MyDataset output/advanced_R config/palette.json --formats=pdf,svg
~~~

See the figure catalog for each module's inputs and output filenames. H&E requires registered coordinates. Graph boundaries are edge disagreements rather than physical contours. Ternary evidence requires comparable nonnegative scores. GSEA and ligand–receptor panels use supplied analysis results.
