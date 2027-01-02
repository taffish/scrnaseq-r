# Single-cell RNA-seq in R

Import single-cell RNA-seq matrices into Seurat and use separate R tools for quality control, filtering and analysis.

[TAFFISH](https://taffish.com) assembles and maintains the scrnaseq-r environment. The bundled components are developed by their respective authors.

> If you find TAFFISH useful in your research, please [cite our paper](https://doi.org/10.1093/bioinformatics/btag825).

**TAFFISH Tool** · `scrnaseq-r` · `0.1.0-r1`

📖 **Documentation** — Find installation instructions and package help on [TAFFISH Hub](https://taffish.github.io/en/apps/scrnaseq-r/0.1.0-r1/).\
📦 **Container images** — Available on [Docker Hub](https://hub.docker.com/r/taffish/scrnaseq-r) and [GHCR](https://github.com/taffish/scrnaseq-r/pkgs/container/scrnaseq-r).

**[Installation](#installation) · [Quick Start](#quick-start) · [Usage](#usage) · [Inputs and Outputs](#inputs-and-outputs) · [Technical Details](#technical-details) · [Citation](#license-and-citation)**

## What's Included

**R 4.5.2** includes Seurat 5.5.0 on Linux amd64. Choose `Rscript` before a script path and load `library(Seurat)` or use the `R` console. The bundled 0.1.0 helpers are separate commands.

| Purpose | Packages and versions |
| --- | --- |
| Objects | `Seurat 5.5.0` · `SeuratObject 5.4.0` · `Matrix 1.7-5` · `SingleCellExperiment 1.32.0` |
| Analysis | `harmony 2.0.2` · `presto 1.0.0` · `sctransform 0.4.3` |
| Files | `data.table 1.18.2.1` · `jsonlite 2.0.0` |
| Plots | `ggplot2 4.0.3` · `patchwork 1.3.2` · `cowplot 1.2.0` · `pheatmap 1.0.13` |

- **Input and checks** — `scrnaseq-r-import`, `scrnaseq-r-qc` and `scrnaseq-r-filter`.
- **Analysis and reporting** — `scrnaseq-r-analysis`, `scrnaseq-r-marker`, `scrnaseq-r-annotate` and `scrnaseq-r-summarize`.
- **Versions** — `scrnaseq-r-versions` lists selected packages.

The site library takes priority over the base image copies of `Matrix 1.7-4` and `cluster 2.1.8.1`. Supply your own matrices and marker tables. The helpers do not download a reference atlas.

**Other installed R packages**

- **A–C** — `abind 1.4-8`, `ape 5.8-1`, `arrow 23.0.1.2`, `askpass 1.2.1`, `assertthat 0.2.1`, `assorthead 1.4.0`, `backports 1.5.0`, `base 4.5.2`, `base64enc 0.1-6`, `beachmat 2.26.0`, `beeswarm 0.4.0`, `BH 1.90.0-1`, `Biobase 2.70.0`, `BiocGenerics 0.56.0`, `BiocIO 1.20.0`, `BiocManager 1.30.27`, `BiocParallel 1.44.0`, `biocViews 1.78.2`, `Biostrings 2.78.0`, `bit 4.6.0`, `bit64 4.6.0-1`, `bitops 1.0-9`, `blob 1.3.0`, `boot 1.3-32`, `BPCells 0.3.1`, `brew 1.0-10`, `brio 1.1.5`, `broom 1.0.12`, `bslib 0.10.0`, `cachem 1.1.0`, `Cairo 1.7-0`, `callr 3.7.6`, `caTools 1.18.3`, `cellranger 1.1.0`, `cigarillo 1.0.0`, `class 7.3-23`, `classInt 0.4-11`, `cli 3.6.6`, `clipr 0.8.0`, `cluster 2.1.8.2`, `codetools 0.2-20`, `combinat 0.0-8`, `commonmark 2.0.0`, `compiler 4.5.2`, `conflicted 1.2.0`, `cpp11 0.5.3`, `crayon 1.5.3`, `credentials 2.0.3`, `crosstalk 1.2.2`, `curl 7.0.0`.
- **D–H** — `datasets 4.5.2`, `DBI 1.3.0`, `dbplyr 2.5.2`, `DDRTree 0.1.6`, `DelayedArray 0.36.1`, `DelayedMatrixStats 1.32.0`, `deldir 2.0-4`, `DEoptimR 1.1-4`, `desc 1.4.3`, `DESeq2 1.50.2`, `devtools 2.5.1`, `diffobj 0.3.6`, `digest 0.6.39`, `dotCall64 1.2`, `downlit 0.4.5`, `dplyr 1.2.0`, `dqrng 0.4.1`, `dtplyr 1.3.3`, `duckdb 1.4.4`, `e1071 1.7-17`, `ellipsis 0.3.3`, `enrichR 3.4`, `evaluate 1.0.5`, `fansi 1.0.7`, `farver 2.1.2`, `fastDummies 1.7.6`, `fastICA 1.2-7`, `fastmap 1.2.0`, `fitdistrplus 1.2-6`, `FNN 1.1.4.1`, `fontawesome 0.5.3`, `forcats 1.0.1`, `foreign 0.8-90`, `formatR 1.14`, `fs 2.1.0`, `fst 0.9.8`, `fstcore 0.10.0`, `futile.logger 1.4.9`, `futile.options 1.0.1`, `future 1.70.0`, `future.apply 1.20.2`, `gargle 1.6.1`, `generics 0.1.4`, `GenomeInfoDb 1.46.2`, `GenomicAlignments 1.46.0`, `GenomicRanges 1.62.1`, `gert 2.3.1`, `ggbeeswarm 0.7.3`, `ggrastr 1.0.2`, `ggrepel 0.9.8`, `ggridges 0.5.7`, `gh 1.5.0`, `gitcreds 0.1.2`, `glmGamPoi 1.22.0`, `globals 0.19.1`, `glue 1.8.0`, `goftest 1.2-3`, `googledrive 2.1.2`, `googlesheets4 1.1.2`, `gplots 3.3.0`, `graph 1.88.1`, `graphics 4.5.2`, `grDevices 4.5.2`, `grid 4.5.2`, `gridExtra 2.3`, `gtable 0.3.6`, `gtools 3.9.5`, `h5mread 1.2.1`, `haven 2.5.5`, `HDF5Array 1.38.0`, `hdf5r 1.3.12`, `here 1.0.2`, `hexbin 1.28.5`, `highr 0.12`, `hms 1.1.4`, `HSMMSingleCell 1.30.0`, `htmltools 0.5.9`, `htmlwidgets 1.6.4`, `httpuv 1.6.16`, `httr 1.4.8`, `httr2 1.2.2`.
- **I–P** — `ica 1.0-3`, `ids 1.0.1`, `igraph 2.3.0`, `ini 0.3.1`, `IRanges 2.44.0`, `irlba 2.3.7`, `isoband 0.3.0`, `jquerylib 0.1.4`, `kernlab 0.9-33`, `KernSmooth 2.23-26`, `knitr 1.51`, `labeling 0.4.3`, `Lahman 14.0-0`, `lambda.r 1.2.4`, `later 1.4.8`, `lattice 0.22-7`, `lazyeval 0.2.3`, `leidenbase 0.1.36`, `lifecycle 1.0.5`, `limma 3.66.0`, `listenv 0.10.1`, `lmtest 0.9-40`, `locfit 1.5-9.12`, `lubridate 1.9.5`, `magrittr 2.0.5`, `MASS 7.3-65`, `MAST 1.36.0`, `mathjaxr 2.0-0`, `MatrixGenerics 1.22.0`, `MatrixModels 0.5-4`, `matrixStats 1.5.0`, `memoise 2.0.1`, `metap 1.13`, `methods 4.5.2`, `mgcv 1.9-3`, `mime 0.13`, `miniUI 0.1.2`, `mixtools 2.0.0.1`, `mnormt 2.1.2`, `modelr 0.1.11`, `monocle 2.38.0`, `multcomp 1.4-30`, `multtest 2.66.0`, `mutoss 0.1-14`, `mvtnorm 1.3-7`, `nlme 3.1-168`, `nnet 7.3-20`, `numDeriv 2016.8-1.1`, `nycflights13 1.0.2`, `openssl 2.3.5`, `otel 0.2.0`, `pak 0.9.5`, `parallel 4.5.2`, `parallelly 1.47.0`, `pbapply 1.7-4`, `pillar 1.11.1`, `pkgbuild 1.4.8`, `pkgconfig 2.0.3`, `pkgdown 2.2.0`, `pkgload 1.5.2`, `plotly 4.12.0`, `plotrix 3.8-14`, `plyr 1.8.9`, `png 0.1-9`, `polyclip 1.10-7`, `praise 1.0.0`, `prettyunits 1.2.0`, `processx 3.8.6`, `profvis 0.4.0`, `progress 1.2.3`, `progressr 0.19.0`, `promises 1.5.0`, `proxy 0.4-29`, `ps 1.9.1`, `purrr 1.2.1`.
- **Q–S** — `qqconf 1.3.2`, `quantreg 6.1`, `R.methodsS3 1.8.2`, `R.oo 1.27.1`, `R.utils 2.13.0`, `R6 2.6.1`, `ragg 1.5.1`, `RANN 2.6.2`, `rappdirs 0.3.4`, `RBGL 1.86.0`, `rbibutils 2.4.1`, `rcmdcheck 1.4.0`, `RColorBrewer 1.1-3`, `Rcpp 1.1.1-1.1`, `RcppAnnoy 0.0.23`, `RcppArmadillo 15.2.4-1`, `RcppEigen 0.3.4.0.2`, `RcppHNSW 0.6.0`, `RcppParallel 5.1.11-2`, `RcppProgress 0.4.2`, `RcppTOML 0.2.3`, `RCurl 1.98-1.18`, `Rdpack 2.6.6`, `readr 2.2.0`, `readxl 1.4.5`, `rematch 2.0.0`, `rematch2 2.1.2`, `remotes 2.5.0`, `reprex 2.1.1`, `reshape2 1.4.5`, `restfulr 0.0.16`, `reticulate 1.46.0`, `Rfast 2.1.5.2`, `Rfast2 0.1.5.6`, `rhdf5 2.54.1`, `rhdf5filters 1.22.0`, `Rhdf5lib 1.32.0`, `RhpcBLASctl 0.23-42`, `Rhtslib 3.6.0`, `rjson 0.2.23`, `rlang 1.2.0`, `RMariaDB 1.3.5`, `rmarkdown 2.30`, `Rnanoflann 0.0.3`, `robustbase 0.99-7`, `ROCR 1.0-12`, `roxygen2 7.3.3`, `rpart 4.1.24`, `RPostgres 1.4.10`, `rprojroot 2.1.1`, `Rsamtools 2.26.0`, `RSpectra 0.16-2`, `RSQLite 2.4.6`, `rstudioapi 0.18.0`, `rsvd 1.0.5`, `rtracklayer 1.70.1`, `Rtsne 0.17`, `RUnit 0.4.33.1`, `rversions 3.0.0`, `rvest 1.0.5`, `s2 1.1.9`, `S4Arrays 1.10.1`, `S4Vectors 0.48.1`, `S7 0.2.1`, `sandwich 3.1-1`, `sass 0.4.10`, `scales 1.4.0`, `scattermore 1.2`, `segmented 2.2-1`, `selectr 0.5-1`, `Seqinfo 1.0.0`, `sessioninfo 1.2.3`, `sf 1.1-0`, `shiny 1.13.0`, `sitmo 2.0.2`, `slam 0.1-55`, `sn 2.1.3`, `snow 0.4-4`, `sourcetools 0.1.7-1`, `sp 2.2-1`, `spam 2.11-3`, `SparseArray 1.10.10`, `SparseM 1.84-2`, `sparseMatrixStats 1.22.0`, `spatial 7.3-18`, `spatstat.data 3.1-9`, `spatstat.explore 3.8-0`, `spatstat.geom 3.7-3`, `spatstat.random 3.4-5`, `spatstat.sparse 3.1-0`, `spatstat.univar 3.1-7`, `spatstat.utils 3.2-2`, `splines 4.5.2`, `statmod 1.5.1`, `stats 4.5.2`, `stats4 4.5.2`, `stringi 1.8.7`, `stringr 1.6.0`, `SummarizedExperiment 1.40.0`, `survival 3.8-3`, `sys 3.4.3`, `systemfonts 1.3.2`.
- **T–Z** — `tcltk 4.5.2`, `tensor 1.5.1`, `testthat 3.3.2`, `textshaping 1.0.5`, `TFisher 0.2.0`, `TH.data 1.1-5`, `tibble 3.3.1`, `tidyr 1.3.2`, `tidyselect 1.2.1`, `tidyverse 2.0.0`, `timechange 0.4.0`, `tinytex 0.58`, `tools 4.5.2`, `translations 4.5.2`, `tzdb 0.5.0`, `UCSC.utils 1.6.1`, `units 1.0-1`, `urlchecker 1.0.1`, `usethis 3.2.1`, `utf8 1.2.6`, `utils 4.5.2`, `uuid 1.2-2`, `uwot 0.2.4`, `vctrs 0.7.1`, `VGAM 1.1-14`, `vipor 0.4.7`, `viridis 0.6.5`, `viridisLite 0.4.3`, `vroom 1.7.0`, `waldo 0.6.2`, `whisker 0.4.1`, `withr 3.0.2`, `wk 0.9.5`, `WriteXLS 6.8.0`, `xfun 0.56`, `XML 3.99-0.23`, `xml2 1.5.2`, `xopen 1.0.1`, `xtable 1.8-8`, `XVector 0.50.0`, `yaml 2.3.12`, `zigg 0.0.2`, `zip 2.3.3`, `zoo 1.8-15`.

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
