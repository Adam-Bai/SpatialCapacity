# Figure assembly and spatial QC

[Overview](../README.md) · [Figure catalog](../FIGURE_INDEX.md) · [Input data](../DATA_INDEX.md)

## Spatial QC
- Class counts, cumulative class imbalance curve, observed K, entropy-effective K and largest domain fraction.
- UMI, detected genes, mitochondrial fraction and capacity distributions when supplied; UMI-capacity hexbin.
- Degree distributions and spatial degree maps from supplied undirected graph.
- Neighborhood mixing and homophily from labeled graph endpoints; descriptive fractions, not enrichment tests.
- Moran's I for capacity, UMI, entropy and evidence variables. Uses symmetric unit weights on supplied undirected edges. Missing measurements remove associated edges. Isolated observed nodes are included in n. No permutation p-value or multiple testing is performed.
- Raw-label ARI/NMI recheck on all labeled spots, with reported-value differences where metrics exist. No training, label mapping, or best-seed selection.
- Input inventory and duplicate-key checks in input_audit.json, including current git commit and dependency versions. Missing optional tables are recorded. Optional spots columns: n_genes, mito_pct, conflict.

## Vector assembly
Optional dependency: activate .venv if used, then python -m pip install -r requirements_assembly.txt.
Example after the demo:
~~~bash
python workflow/assemble.py --root output/demo_v3 --layout workflow/demo_layout.json --output output/demo_v3/Figure_demo.pdf
~~~

For real figures copy demo_layout.json, change demo to false, replace file paths, choose dimensions and panel rectangles in millimeters, top-left origin. Source panels must be single-page PDFs. The compositor fits panels into their boxes without cropping and adds lowercase panel labels. It preserves existing vector content but cannot restore rasterized source layers. Check final text size after scaling; it does not guarantee journal compliance. No automatic scientific panel selection.

## Design references
These projects informed the interfaces; no upstream source code was copied:
- https://github.com/scverse/squidpy — spatial graphs and statistics
- https://github.com/scverse/spatialdata-plot — aligned coordinate layers
- https://github.com/dtm2451/dittoSeq — accessible categorical plots
- https://github.com/thomasp85/patchwork — explicit panel composition
- https://github.com/canzarlab/spatial-domain-analysis-framework — reproducible spatial benchmarks
- https://github.com/zhaofangyuan98/SDMBench — cross-dataset benchmark organization
- https://github.com/py-pdf/pypdf — optional PDF manipulation dependency
