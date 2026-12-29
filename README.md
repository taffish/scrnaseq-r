# Single-cell RNA-seq in R

Import single-cell RNA-seq matrices into Seurat and use separate R tools for quality control, filtering and analysis.

> If you use TAFFISH in your research, please [cite the TAFFISH paper](https://doi.org/10.1093/bioinformatics/btag825).

**TAFFISH Tool** · `scrnaseq-r` · `0.1.0-r1` · [TAFFISH Hub](https://taffish.github.io/en/apps/scrnaseq-r/0.1.0-r1/)

**[Installation](#installation) · [Quick Start](#quick-start) · [Usage](#usage) · [Inputs and Outputs](#inputs-and-outputs) · [Technical Details](#technical-details) · [Citation](#license-and-citation)**

## Installation

New to TAFFISH? [Install TAFFISH](https://github.com/taffish/taffish-docs/blob/main/en/quick-start.en.md#install-taffish) and prepare a supported container backend first.

Container platforms: `linux/amd64`.

```sh
taf update
taf install scrnaseq-r 0.1.0-r1
```

## Quick Start

Place `matrix.mtx.gz`, `barcodes.tsv.gz` and `features.tsv.gz` or `genes.tsv.gz` in `filtered_feature_bc_matrix/`. Provide `cells.tsv` with a matching `cell_barcode` column and use a fresh, writable `import-results/` directory.

```sh
taf-scrnaseq-r-v0.1.0-r1 scrnaseq-r-import \
  --matrix-dir filtered_feature_bc_matrix \
  --metadata cells.tsv \
  --sample-id sample1 \
  --outdir import-results
```

Read `import-results/tables/input_summary.tsv` and check the metadata in the same directory. The Seurat object is `import-results/seurat.raw.rds`.

## Usage

Use `scrnaseq-r-import` for 10x or Seurat input and `scrnaseq-r-qc` to review cell and feature metrics.

### Included Runtime

The image extends `taf-seurat` and therefore includes R 4.5.2, Seurat 5.5.0,
SeuratObject 5.4.0, Matrix, data.table, jsonlite, ggplot2, patchwork, cowplot,
pheatmap, hdf5r, SingleCellExperiment, glmGamPoi, MAST, harmony, and the rest
of the package set inherited from the validated Seurat runtime.

Print bundled versions:

```sh
taf-scrnaseq-r scrnaseq-r-versions --tsv
```

The r1 dependency set covers the helper features implemented here: 10x matrix
and 10x H5 import, Seurat RDS handoff, QC metrics, explicit filtering,
log-normalize or SCTransform analysis, PCA, neighbors, UMAP, clustering, marker
ranking with Wilcoxon or MAST, simple marker-overlap candidate annotation,
TSV/JSON output, and static PNG/PDF plots.

The container does not install SeuratDisk, zellkonverter, DropletUtils, scater,
scran, Signac, Azimuth, SeuratData, CellTypist, SingleR, or reference atlases.
Those packages correspond to cross-ecosystem object conversion, multimodal
analysis, reference/model-driven annotation, or larger optional analysis
decisions. They should be added later only when a flow explicitly needs that
method and the resource, model, license, and smoke boundaries are clear.

### Helper Commands

Because `command_mode = true`, call helper commands explicitly:

```sh
taf-scrnaseq-r scrnaseq-r-import --help
taf-scrnaseq-r scrnaseq-r-qc --help
taf-scrnaseq-r scrnaseq-r-filter --help
taf-scrnaseq-r scrnaseq-r-analysis --help
taf-scrnaseq-r scrnaseq-r-marker --help
taf-scrnaseq-r scrnaseq-r-annotate --help
taf-scrnaseq-r scrnaseq-r-summarize --help
```

The default command is `Rscript`, so custom scripts can run in the same pinned
runtime:

```sh
taf-scrnaseq-r Rscript analysis.R
```

### QC

`scrnaseq-r-qc` calculates per-cell and per-feature QC metrics and writes review
plots plus suggested thresholds. Suggested thresholds are advisory only;
downstream flows must not silently treat them as final user decisions.

```sh
taf-scrnaseq-r scrnaseq-r-qc \
  --rds import-results/seurat.raw.rds \
  --outdir qc-results
```

Main outputs:

```text
qc-results/
  seurat.qc.rds
  tables/
    qc_metrics_cells.tsv
    qc_metrics_genes.tsv
    suggested_thresholds.tsv
    run_config.template.tsv
    qc_summary.tsv
    sample_qc_summary.tsv
  plots/
    qc_violin.png/.pdf
    umi_gene_scatter.png/.pdf
    mito_distribution.png/.pdf
    sample_qc_summary.png/.pdf
  versions.tsv
  run.manifest.json
```

### Filtering

Filtering requires explicit thresholds either as CLI options or a config TSV.
This is intentional: QC threshold selection is a review point in scRNA-seq.

```sh
taf-scrnaseq-r scrnaseq-r-filter \
  --rds qc-results/seurat.qc.rds \
  --min-features 200 \
  --max-mito-pct 10 \
  --min-cells-per-gene 3 \
  --outdir filter-results
```

Main outputs:

```text
filter-results/
  seurat.filtered.rds
  tables/
    config.used.tsv
    review_decisions.tsv
    filter_summary.tsv
    retained_cells.tsv
    removed_cells.tsv
    retained_features.tsv
    removed_features.tsv
  plots/filter_before_after.png/.pdf
  versions.tsv
  run.manifest.json
```

### Analysis

`scrnaseq-r-analysis` runs a conservative Seurat route: normalization,
variable-feature selection, scaling, PCA, neighbors, clustering, and UMAP.

```sh
taf-scrnaseq-r scrnaseq-r-analysis \
  --rds filter-results/seurat.filtered.rds \
  --normalization log-normalize \
  --resolution 0.8 \
  --dims 30 \
  --outdir analysis-results
```

R-specific optional paths:

- `--normalization sctransform` uses Seurat SCTransform, with glmGamPoi when
  available.
- `--batch-method harmony --batch-key batch` runs Harmony before neighbors and
  UMAP when more than one batch is present and the dataset is large enough for
  Harmony's model fitting.

Main outputs:

```text
analysis-results/
  seurat.analysis.rds
  tables/
    variable_features.tsv
    pca_embeddings.tsv
    umap_embeddings.tsv
    clusters.tsv
    cluster_composition.tsv
  plots/
    pca_by_cluster.png/.pdf
    umap_by_cluster.png/.pdf
    umap_by_sample.png/.pdf
  versions.tsv
  run.manifest.json
```

### Markers

`scrnaseq-r-marker` ranks markers for clusters in a processed Seurat object.

```sh
taf-scrnaseq-r scrnaseq-r-marker \
  --rds analysis-results/seurat.analysis.rds \
  --cluster-column seurat_clusters \
  --test wilcox \
  --outdir marker-results
```

`--test MAST` is also available because MAST is included in the runtime.

Main outputs:

```text
marker-results/
  seurat.marker.rds
  markers/
    cluster_markers.tsv
    top_markers.tsv
    cluster_marker_summary.tsv
  plots/
    marker_dotplot.png/.pdf
    marker_heatmap.png/.pdf
  versions.tsv
  run.manifest.json
```

### Candidate Annotation

`scrnaseq-r-annotate` supports simple candidate annotations from either manual
cluster labels or marker overlap. It does not perform reference/model-driven
cell typing.

```sh
taf-scrnaseq-r scrnaseq-r-annotate \
  --rds analysis-results/seurat.analysis.rds \
  --markers marker-results/markers/cluster_markers.tsv \
  --marker-db marker_genes.tsv \
  --outdir annotation-results
```

Expected marker database columns:

```text
cell_type	gene
T_cell	CD3D
B_cell	MS4A1
```

Main outputs:

```text
annotation-results/
  seurat.annotated.rds
  annotation/
    cluster_annotation.tsv
    cell_annotation.tsv
  plots/umap_by_candidate_annotation.png/.pdf
  versions.tsv
  run.manifest.json
```

### Summary

`scrnaseq-r-summarize` exports object summaries and metadata:

```sh
taf-scrnaseq-r scrnaseq-r-summarize \
  --rds analysis-results/seurat.analysis.rds \
  --outdir summary-results
```

Main outputs:

```text
summary-results/
  tables/
    seurat_summary.tsv
    cell_metadata.tsv
    feature_metadata.tsv
    clusters.tsv
  versions.tsv
  run.manifest.json
```

### TAFFISH help

```sh
taf-scrnaseq-r-v0.1.0-r1 --help
```

See [this release on TAFFISH Hub](https://taffish.github.io/en/apps/scrnaseq-r/0.1.0-r1/) for the original help and, where available, structured guides, parameters and command previews.

## Inputs and Outputs

### Supported Inputs

`scrnaseq-r-import` supports:

- canonical 10x matrix directory containing `matrix.mtx.gz`,
  `features.tsv.gz` or `genes.tsv.gz`, and `barcodes.tsv.gz`
- 10x HDF5 feature-barcode matrix
- existing Seurat `.rds`
- optional cell metadata TSV with a `cell_barcode`, `barcode`, `cell`, or
  `cell_id` column

Example:

```sh
taf-scrnaseq-r scrnaseq-r-import \
  --matrix-dir filtered_feature_bc_matrix \
  --metadata cells.tsv \
  --sample-id sample1 \
  --outdir import-results
```

Main outputs:

```text
import-results/
  seurat.raw.rds
  tables/
    input_summary.tsv
    cell_metadata.tsv
    feature_metadata.tsv
    matrix_qc_probe.tsv
  versions.tsv
  run.manifest.json
```

## Technical Details

Release: [v0.1.0-r1](https://github.com/taffish/scrnaseq-r/tree/v0.1.0-r1) · [Package manifest](https://github.com/taffish/scrnaseq-r/blob/6b7a11893a4a448eb6c8456812af9a606fa833b7/taffish.toml) · Image: `ghcr.io/taffish/scrnaseq-r:0.1.0-r1`

<details>
<summary>Package overview</summary>

`taf-scrnaseq-r` is a TAFFISH first-party R/Seurat runtime and helper toolkit
for matrix-level single-cell RNA-seq workflows. It is the R/Seurat counterpart
to `taf-scrnaseq-python`: both provide stable helper commands and fixed output
contracts for downstream `scrnaseq-*` flows, but they are alternative backends
rather than mandatory steps in one pipeline.

It is not a one-command black-box scRNA-seq workflow. The flow layer remains
responsible for project directories, step logs, provenance, report assembly,
and review checkpoints. This tool provides reusable, versioned helper commands.

</details>

<details>
<summary>Package Identity</summary>

- name: `scrnaseq-r`
- command: `taf-scrnaseq-r`
- kind: `tool`
- TAFFISH version: `0.1.0-r1`
- container image: `ghcr.io/taffish/scrnaseq-r:0.1.0-r1`
- default command: `Rscript`
- upstream type: TAFFISH first-party runtime
- base runtime: `ghcr.io/taffish/seurat:5.5.0-r1`
- native platform: `linux/amd64`
- package/helper license: Apache-2.0
- Seurat upstream license: MIT + file LICENSE

The base `taf-seurat` runtime is `linux/amd64`. This app declares
`--platform linux/amd64` for Docker and Podman so arm64 hosts can run it through
amd64 emulation. This is not native arm64 support.

</details>

<details>
<summary>Backend Relationship</summary>

`scrnaseq-r` and `scrnaseq-python` should be treated as alternative matrix-level
backends:

```text
10x matrix / matrix-level inputs
  -> taf-scrnaseq-python -> AnnData h5ad + common TSV/plot contract
  -> taf-scrnaseq-r      -> Seurat RDS  + common TSV/plot contract
```

They should not be chained by default. Python uses AnnData/h5ad as the internal
handoff object; R uses Seurat RDS. Downstream report flows should consume the
common tables, plots, versions, and manifests rather than depending on the
internal object format.

</details>

<details>
<summary>Boundaries</summary>

r1 is offline and matrix-level. It does not run Cell Ranger, quantify FASTQs,
download references, download atlases, perform Azimuth/SingleR/CellTypist
annotation, run scATAC workflows, convert h5ad/RDS objects, or make final
biological cell-type decisions.

The helper CLIs are stable flow-facing interfaces for common Seurat steps. They
do not replace full custom R analysis. Users can always run their own scripts
through `taf-scrnaseq-r Rscript script.R`.

The image inherits the `linux/amd64` Seurat runtime. arm64 hosts can run it via
Docker/Podman amd64 emulation because the wrapper declares `--platform
linux/amd64`; this should not be described as native arm64 support.

</details>

<details>
<summary>Smoke Coverage</summary>

Smoke tests check:

- `scrnaseq-r-versions` reports `scrnaseq-r 0.1.0` and Seurat 5.5.0.
- required R packages can be loaded.
- helper help pages are available.
- a tiny synthetic 10x matrix workflow runs offline:
  import, QC, explicit filtering, Seurat analysis, marker ranking, marker
  overlap annotation, summary export, RDS output, TSV output, and PNG/PDF
  plots.

Each smoke test creates its own `/tmp/taf-scrnaseq-r-*` workspace and does not
use network access, external references, atlases, or datasets.

</details>

## License and Citation

TAFFISH packaging: `Apache-2.0`.

Upstream license information: Apache-2.0.

### Citation

For Seurat v5, cite:

Hao et al. Dictionary learning for integrative, multimodal and scalable
single-cell analysis. Nature Biotechnology (2023). DOI:
10.1038/s41587-023-01767-y.

### Citing TAFFISH

Han K et al. [TAFFISH: shell-native command-level reproducibility for bioinformatics](https://doi.org/10.1093/bioinformatics/btag825). *Bioinformatics*. 2026;42(12):btag825.
