# Extended spatial omics figures

[Figure catalog](../FIGURE_INDEX.md) · [Input data](../DATA_INDEX.md) · [Templates](../source_data/templates)

These modules are visualization-only interfaces. Use outputs from validated upstream methods or manually supplied geometry. They do not estimate ligand–receptor communication, WNN, pseudotime, RNA velocity, cell-type fractions, gene networks, ontology hierarchies or section registration.

## Usage

From visualization (with the plotting environment activated):

~~~bash
python advanced/run.py --input source_data/MyDataset --output output/advanced --formats pdf,svg
~~~

Or use the existing batch command:

~~~bash
bash run_v3.sh source_data/MyDataset output/MyDataset pdf,svg
~~~

Supply only populated tables relevant to your figures. All numeric values must be finite. Identifiers must match upstream files exactly. Spatial axes use x-right/y-down; embedding axes use Cartesian orientation. The same output may have multiple panels by dataset, sample, gene, lineage, modality or level.

## Networks — networks.py

| Input | Exact columns after dataset,sample | Interpretation |
|---|---|---|
| communication_edges.csv | sender_spot,receiver_spot,ligand,receptor,score | Directed supplied communication links; up to 200 strongest absolute scores per ligand/receptor/slice; sign encoded by color |
| coexpression_edges.csv | gene_a,gene_b,weight | Undirected weighted edges, no duplicates or self loops; weights may be signed |
| regulon_edges.csv | regulator,target,weight | Directed supplied regulatory associations; sign encoded by color |
| wnn_edges.csv | spot_a,spot_b,modality,weight | Undirected supplied multimodal graph, nonnegative weights; one spatial map per modality |

Communication and WNN endpoints refer to spots.csv in the same dataset/sample. Coexpression and regulon networks display up to 150 strongest absolute-weight edges with a deterministic circular layout; at most 100 displayed nodes. This is a visual subgraph, not an inferred relationship. Do not interpret an edge as evidence of causal regulation or physical cell communication.

## Trajectories — trajectories.py

| Input | Exact columns after dataset,sample | Interpretation |
|---|---|---|
| pseudotime.csv | spot_id,lineage,pseudotime | Per-lineage scalar from a specified upstream method; plotted on matching spots or supplied UMAP |
| trajectory_nodes.csv | space,node,x,y | Supplied path coordinates; space is spatial or embedding |
| trajectory_edges.csv | space,node_a,node_b | Edges between supplied path nodes in the same coordinate system |
| velocity.csv | space,spot_id,x,y,vx,vy | Supplied vectors; arrows use actual coordinate units |
| velocity_grid.csv | space,x,y,vx,vy | Complete uniformly spaced rectangular grid for Matplotlib streamlines |

Pseudotime maps require spots.csv and/or embedding.csv. Trajectory nodes and edges are supplied together. Velocity components must already be projected into the plotted coordinate space; the toolkit neither estimates RNA kinetics nor projects gene-space velocities. Streamlines visualize supplied regular-grid vectors, not newly inferred trajectories.

## Anatomy and composition — anatomy.py

| Input | Exact columns after dataset,sample | Interpretation |
|---|---|---|
| deconvolution.csv | spot_id,cell_type,fraction,radius | Fractions in [0,1] summing to one per spot; positive radius in coordinate units, identical across cell types for that spot |
| registered_sections.csv | spot_id,x,y,z,domain | Already registered serial-section points; x/y/z in the same physical units and frame |
| contours.csv | level,domain,polygon,vertex,x,y | Ordered vertices of supplied closed polygon outlines; at least three distinct vertices |

Deconvolution requires spots.csv; it outputs pie maps, largest-fraction labels and per-type fraction atlases. The largest fraction is not an independent cell-type classification. Pie rendering limits the total sector count to 150,000; use a defined ROI if necessary.

Serial sections are plotted as 3D registered points and orthogonal projections, not a reconstructed volume or surface. Registration and anatomical orientation must be established independently. Multiscale contours display supplied polygon boundaries without inferring masks, topology, segmentation or anatomical regions.

## Pathway summaries — enrichment.py

| Input | Exact columns | Interpretation |
|---|---|---|
| pathway_scores.csv | term,unit,score | Supplied scores; KDE densities independently scaled for each term; median indicated |
| enrichment_tree.csv | analysis,parent,child,score | Supplied rooted tree, one parent per child; child score controls node color |

A pathway ridge plot is descriptive, not a GSEA significance test. For ontology trees, provide a rooted tree or an explicitly chosen tree projection of a DAG; do not treat the displayed hierarchy as the complete GO ontology. Trees are limited to 120 nodes.

## Reproduce a synthetic example

~~~bash
python advanced/demo.py
python tests/check_extended.py
~~~

The smoke test generates the synthetic inputs and checks PDF output families. It does not validate upstream scientific estimators or establish biological findings.
