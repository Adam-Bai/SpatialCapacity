# v0.5: observed molecular analysis (not just plotting)

## Statistical safeguards

- Single-slice gene/domain summaries are descriptive. Do not treat Visium spots, serial sections, or random seeds as independent patients or mice.
- Confirmatory DE requires independent biological donors, the same two domains present in each included donor, and a prespecified contrast. Multiple sections of a donor are aggregated together. Default minimum is 20 spots per domain/donor and at least 3 paired donors; these are safeguards, not a power guarantee.
- If domains were learned from the same RNA matrix, DE and marker results are exploratory/post-selection. Independent validation, held-out molecular evidence, or external annotations are needed for confirmatory claims.
- Raw count layer, species, gene namespace, contrast, grouping, eligible donors, exclusion/QC and tested gene universe must be documented. No automatic annotation selection, normalization of already normalized counts, or silent gene-ID mapping.
- Do not concatenate unrelated donors or treat mouse brain anterior single-slice data as replicated animal-level DE.

## 1. Marker summary or paired pseudobulk export

Optional AnnData dependency: activate the plotting .venv if used, then install requirements_adapters.txt. Specify the actual raw count layer (X only if it is raw), domain column, exact genes, and independent donor column.

Descriptive (single slice is allowed):

    python analysis/export_counts.py /path/to/results.h5ad --output source_data/BRCA_markers --layer counts --domain reference --marker-gene EPCAM --marker-gene COL1A1

The supplied genes are examples, not automatically validated markers. Output markers.csv contains mean log1p(10000 * raw count / library size) and fraction raw count > 0. No p-values or marker discovery.

Paired donor contrast:

    python analysis/export_counts.py /path/to/combined.h5ad --output source_data/BRCA_contrast --layer counts --domain reference --donor patient_id --target Tumor --comparison Stroma --min-spots 20

Actual labels must replace the illustrative labels. Output pseudobulk_counts.csv, pseudobulk_samples.csv, pseudobulk_qc.csv and counts_manifest.json. Insufficient donors fail explicitly. Use a fresh directory.

## 2. Paired edgeR DE

    Rscript analysis/paired_de.R source_data/BRCA_contrast source_data/BRCA_contrast/de

Uses ~donor+group, filterByExpr, TMM, negative-binomial dispersion and quasi-likelihood F-test. Positive log2FC is target minus comparison. Outputs de.csv, tested_genes.csv, de_library_qc.csv, de_manifest.json. Existing R volcano plot consumes de.csv. These models still need assessment of biological replicates and confounding.

## 3. Offline pathway ORA

    python analysis/ora.py --de source_data/BRCA_contrast/de/de.csv --universe source_data/BRCA_contrast/de/tested_genes.csv --gmt /path/to/species_and_id_matched.gmt --direction up --output source_data/BRCA_contrast/ora_up

Repeat with --direction down in a different directory. Exact tested gene universe required. GMT sets are intersected with that universe before size filters; one-sided hypergeometric test and BH over all eligible terms, including zero-overlap sets. Defaults: FDR<=0.05, absolute log2FC>=1, set size 10–500. Output ora_all_tested.csv, enrichment.csv (overlapping terms only), and ora_manifest.json. If no query genes, fail explicitly. No online gene-set download, species conversion or pathway assertion. Existing enrichment dot plot reads enrichment.csv; plotted overlap does not imply statistical significance.

## 4. Exploratory within-slice spatial variation

    python analysis/spatial_variation.py --input source_data/MouseBrain52 --output output/MouseBrain52/spatial_variation --permutations 999 --seed 42

Requires gene_spatial.csv (all spots per prespecified gene, real zeros included) and spatial_edges.csv (unique undirected graph, no self loops). Standard unit-weight Moran I; isolated nodes are included in N. One-sided permutation p for positive autocorrelation, BH over nonconstant tested genes separately within each slice. Constant genes reported as untested. This tests a within-slice exchangeability null, not independent-patient replication. A graph selected from the same expression data invalidates a straightforward exchangeability interpretation; use an independent geometry-based graph for inference. Preselect genes or test all with explicit --max-genes. With 999 permutations the nominal p floor is 0.001; increase permutations for large families if needed. Outputs spatial_variation.csv and PDF/SVG Moran-I vs adjusted-P plots.

## 5. Plot generated biological results

From visualization, point the existing scripts at the relevant analysis output directory, e.g.:

    Rscript scripts/plot_R.R source_data/BRCA_contrast/de output/BRCA_contrast/de config/palette.json --formats=pdf,svg
    Rscript scripts/plot_R.R source_data/BRCA_contrast/ora_up output/BRCA_contrast/ora_up config/palette.json --formats=pdf,svg

Use separate directories for separate contrasts and directions. Do not merge unrelated DE tables into the single-contrast plotting schema.

## 6. Synthetic smoke test

    bash tests/check_sources.sh
    python tests/analysis_demo.py --output output/analysis_smoke
    python analysis/spatial_variation.py --input output/analysis_smoke --output output/analysis_smoke/svg --permutations 99 --demo
    python analysis/ora.py --de output/analysis_smoke/known_de.csv --universe output/analysis_smoke/known_universe.csv --gmt output/analysis_smoke/synthetic.gmt --direction up --output output/analysis_smoke/ora
    python analysis/export_counts.py output/analysis_smoke/synthetic.h5ad --output output/analysis_smoke/pb --layer X --domain domain --donor donor --target B --comparison A --marker-gene SyntheticGene000
    Rscript analysis/paired_de.R output/analysis_smoke/pb output/analysis_smoke/de

Only the last two commands need the optional AnnData fixture and R edgeR, respectively. All fixtures are synthetic, never scientific results. Source and tests are provided but remote Ubuntu execution has not yet been verified.
