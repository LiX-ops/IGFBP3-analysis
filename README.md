# IGFBP3: representative analysis methods

One main script per method. Human endothelial cells are the primary single-cell
example; duplicate macrophage, CD8 and mouse preprocessing workflows are omitted.
Code and documentation only; external input objects, gene sets and results are
not bundled.

## Methods

| Method | Script | V4 figure example |
|---|---|---|
| Single-cell integration and annotation | [single_cell_endothelial.R](01_single_cell/single_cell_endothelial.R) | Fig1B; FigS1C |
| Observed/expected enrichment | [observed_expected_enrichment.R](02_roe/observed_expected_enrichment.R) | Fig1C |
| Fisher enrichment | [fisher_enrichment.R](03_fisher/fisher_enrichment.R) | Fig3M |
| Cell-level differential expression | [cell_level_differential_expression.R](04_cell_level_degs/cell_level_differential_expression.R) | Fig3B; Fig3C |
| Sample-mean limma | [sample_mean_limma.R](05_limma/sample_mean_limma.R) | Fig1E |
| Gene set enrichment | [gsea.R](06_gsea/gsea.R) | Fig1E |
| UCell signatures | [ucell_signature_scoring.R](07_ucell/ucell_signature_scoring.R) | Fig1D |
| Pseudotime | [endothelial_pseudotime.R](08_trajectory/endothelial_pseudotime.R) | Fig1F; Fig1G |
| Endothelial–TAM communication | [endothelial_tam_cellchat.R](09_cellchat/endothelial_tam_cellchat.R) | Fig3N; Fig3O |
| HUVEC bulk alignment and counting | [huvec_bulk_rnaseq.sh](10_bulk_rnaseq/huvec_bulk_rnaseq.sh) | FigS2D |

These are concise method examples rather than scripts for every manuscript panel.
See `METHOD_FIGURE_MAP.csv` for the exact scope of each example.

## Run

Edit the input paths and output directory at the beginning of the selected script.
Keep the metadata fields, cell labels, thresholds and gene-set collections aligned
with the study. Source Seurat objects already contain cohort-specific QC and
annotations; script 01 does not recreate raw-data processing or curated subtype
labels. Other endothelial examples use the final annotated object as input.

Submit R scripts through PBS using `templates/analysis.pbs`. Bulk script 10 is
itself a PBS script. Create log/output directories and edit the PBS output path
before `qsub`; provide memory appropriate to the input object.

- Script 05 writes the gene ranking read by script 06.
- Script 09 must run in separate R processes with arguments `PostNR` and `PostR`.
  Once both condition networks exist, it renders their EC→TAM views together.
- Script 03 demonstrates Fisher testing using existing macrophage annotations,
  without including a macrophage clustering pipeline.
- Script 04 retains only the endothelial comparison from the mouse DEG loop,
  without including a mouse preprocessing pipeline.

## Dependencies

Recorded downstream environment: R 4.4.1; Seurat 5.3.1, limma 3.62.2,
fgsea 1.32.4, UCell 2.10.1, Monocle3 1.3.1 and CellChat 2.2.0.
Additional dependencies are declared in the scripts: Matrix, dplyr, Startrac,
ComplexHeatmap, circlize, RColorBrewer, igraph, SingleCellExperiment,
SummarizedExperiment, ggplot2, ggrastr and future. Figures using Arial require
that font on the rendering system. These records are not a complete lockfile.
Bulk processing uses the original fastp, HISAT2 2.2.1, samtools and
featureCounts 2.1.1 tools, human GRCh38 and GRCh38.112 gene annotation.

## Scope and verification

The examples retain the original core calculations and documented parameters,
while removing alternative analyses and repeated outputs. Figure examples identify
the source analyses, not a promise of pixel-identical final artwork: several plots
are simplified. UMAP cell points use an opaque raster layer with a square black
frame, following the requested export style.

The original HUVEC DESeq2/GSEA generation script is not recovered; script 10
therefore stops at alignment/counting. The missing expression-density and
16-tissue correlation implementations are omitted. No 51-tissue substitute is
included. No raw-data or gene-set versions have been invented.

R syntax was checked and standard formatting applied on the server via PBS.
Formatting preserved parsed R expressions. Lightweight checks compared Fisher,
sample-mean aggregation, limma and fgsea calculations with the archived code;
UCell Z-score calculations and CellChat core calls were also checked.
Full-data analyses and pixel-level figure comparisons were not rerun.

Each script's original sources and hashes are listed in `SOURCE_PROVENANCE.csv`.
No open-source license has been selected for this package.
