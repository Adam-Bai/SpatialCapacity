# Native data adapters

[Overview](../README.md) · [Figure catalog](../FIGURE_INDEX.md) · [Input data](../DATA_INDEX.md)

Both scripts export one sample per directory. Use unique dataset/sample values and explicit observed metadata. They never invent reference labels, capacity, or model predictions. Existing outputs are not replaced without --overwrite. For multiple slices, prepare separate directories; combine CSVs by identical schemas and keep relative image paths unique before calling the plotting workflow.

## Standard 10x Visium (no new dependencies)
From visualization:
~~~bash
python adapters/prepare_visium.py --spatial-dir /path/to/spatial --metadata /path/to/spot_results.csv --dataset MyDataset --sample Slice01 --output source_data/MyDataset --barcode spot_id --reference reference --capacity capacity --image hires
~~~

The metadata must contain barcode, reference and capacity columns (actual names passed on CLI). Standard Space Ranger full-resolution pixel columns are scaled by the matching hires/lowres factor. Coordinates use x=column, y=row. Does not read 10x gene matrices or support Visium HD parquet.

## AnnData
Install optional dependency inside the plotting environment:
~~~bash
python -m pip install -r requirements_adapters.txt
~~~

Example (substitute exact obs/obsm names, not guessed fields):
~~~bash
python adapters/prepare_h5ad.py /path/to/results.h5ad --output source_data/MyDataset --dataset MyDataset --sample Slice01 --reference reference --capacity capacity --spatial-key spatial --prediction SpatialCapacity=pred --embedding-key X_umap --field umi=total_counts --gene Mbp --gene Snap25
~~~

Optional --layer names the supplied expression matrix; default X. --graph names an explicit symmetric obsp graph; graph weights are discarded intentionally for unit-weight QC. --image must match spatial pixel coordinates exactly. --field can map umi, n_genes, mito_pct, RNA, Histology, Spatial, entropy, conflict. All gene names must match var_names exactly. No normalization, DE, UMAP fitting, coordinate registration, or arbitrary graph construction.
