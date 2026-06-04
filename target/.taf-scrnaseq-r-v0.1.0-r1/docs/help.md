scrnaseq-r 0.1.0-r1

TAFFISH first-party R/Seurat helper runtime for matrix-level single-cell
RNA-seq workflows. It is the R/Seurat counterpart to scrnaseq-python: both are
alternative backends with similar table, plot, version, and manifest contracts.
They are not meant to be chained by default.

TAFFISH wrapper usage:
  taf-scrnaseq-r --help
  taf-scrnaseq-r --version
  taf-scrnaseq-r Rscript analysis.R
  taf-scrnaseq-r scrnaseq-r-versions --tsv

Default command:
  Rscript

Helper commands:
  scrnaseq-r-import
      Import 10x matrix directory, 10x H5, or Seurat RDS into a Seurat RDS
      handoff plus metadata and input summary tables.

  scrnaseq-r-qc
      Compute per-cell and per-feature QC metrics, advisory threshold tables,
      and review plots.

  scrnaseq-r-filter
      Apply explicit QC thresholds and record retained/removed cells and
      features.

  scrnaseq-r-analysis
      Run Seurat normalization, variable features, scaling, PCA, neighbors,
      clustering, and UMAP. Optional paths include SCTransform and Harmony.

  scrnaseq-r-marker
      Rank cluster markers with Wilcoxon or MAST and write marker tables plus
      dotplot/heatmap figures.

  scrnaseq-r-annotate
      Create simple candidate cluster annotations from manual labels or marker
      overlap. This is not reference/model-driven cell typing.

  scrnaseq-r-summarize
      Export Seurat object summary, cell metadata, feature metadata, and
      cluster tables.

  scrnaseq-r-versions
      Print bundled R, Seurat, SeuratObject, and selected runtime package
      versions.

Examples:
  taf-scrnaseq-r scrnaseq-r-import \
    --matrix-dir filtered_feature_bc_matrix \
    --metadata cells.tsv \
    --sample-id sample1 \
    --outdir import-results

  taf-scrnaseq-r scrnaseq-r-qc \
    --rds import-results/seurat.raw.rds \
    --outdir qc-results

  taf-scrnaseq-r scrnaseq-r-filter \
    --rds qc-results/seurat.qc.rds \
    --min-features 200 \
    --max-mito-pct 10 \
    --min-cells-per-gene 3 \
    --outdir filter-results

  taf-scrnaseq-r scrnaseq-r-analysis \
    --rds filter-results/seurat.filtered.rds \
    --normalization log-normalize \
    --resolution 0.8 \
    --dims 30 \
    --outdir analysis-results

  taf-scrnaseq-r scrnaseq-r-analysis \
    --rds filter-results/seurat.filtered.rds \
    --normalization sctransform \
    --outdir analysis-sct

  taf-scrnaseq-r scrnaseq-r-analysis \
    --rds filter-results/seurat.filtered.rds \
    --batch-method harmony \
    --batch-key batch \
    --outdir analysis-harmony

  taf-scrnaseq-r scrnaseq-r-marker \
    --rds analysis-results/seurat.analysis.rds \
    --cluster-column seurat_clusters \
    --test MAST \
    --outdir marker-results

  taf-scrnaseq-r scrnaseq-r-annotate \
    --rds analysis-results/seurat.analysis.rds \
    --markers marker-results/markers/cluster_markers.tsv \
    --marker-db marker_genes.tsv \
    --outdir annotation-results

Included runtime:
  R 4.5.2
  Seurat 5.5.0
  SeuratObject 5.4.0
  Matrix, data.table, jsonlite, ggplot2, patchwork, cowplot, pheatmap,
  hdf5r, SingleCellExperiment, glmGamPoi, MAST, harmony, and inherited
  taf-seurat runtime dependencies.

Inputs:
  10x matrix directory with matrix.mtx.gz, features.tsv.gz or genes.tsv.gz,
  and barcodes.tsv.gz
  10x feature-barcode H5
  Seurat RDS
  optional cell metadata TSV
  optional marker database TSV with cell_type and gene columns
  optional manual cluster labels TSV with cluster and cell_type columns

Outputs:
  Seurat RDS handoff files
  cell and feature metadata TSV
  QC metric TSV
  filter retained/removed TSV
  PCA/UMAP/cluster TSV
  marker TSV
  candidate annotation TSV
  PNG/PDF plots
  versions.tsv
  run.manifest.json

Backend boundary:
  scrnaseq-r and scrnaseq-python should offer comparable matrix-level
  functionality and common report-facing outputs. scrnaseq-r uses Seurat RDS
  internally; scrnaseq-python uses AnnData h5ad internally. h5ad/RDS
  conversion is not part of r1.

Not included in r1:
  Cell Ranger
  FASTQ-to-matrix quantification
  genome references
  reference atlases
  Azimuth
  SingleR
  CellTypist
  SeuratData datasets
  Signac/scATAC workflows
  h5ad/RDS conversion
  final biological cell-type decisions

Platform boundary:
  Native platform is linux/amd64 because the base taf-seurat runtime is
  linux/amd64. Docker and Podman use --platform linux/amd64 for arm64 host
  emulation. This is not native linux/arm64 support.

Smoke:
  Smoke is offline and self-contained. It builds a tiny synthetic 10x matrix
  and runs import, QC, filter, analysis, marker, annotation, and summary
  helpers while checking key RDS, TSV, PNG/PDF, versions, and manifest outputs.
