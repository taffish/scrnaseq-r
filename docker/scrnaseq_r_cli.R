#!/usr/bin/env Rscript

APP_NAME <- "scrnaseq-r"
APP_VERSION <- "0.1.0"
DEFAULT_MITO_PREFIXES <- c("MT-", "mt-", "Mt-")

commands <- c(
  "scrnaseq-r-import",
  "scrnaseq-r-qc",
  "scrnaseq-r-filter",
  "scrnaseq-r-analysis",
  "scrnaseq-r-marker",
  "scrnaseq-r-annotate",
  "scrnaseq-r-summarize",
  "scrnaseq-r-versions"
)

main <- function() {
  prog <- current_program()
  args <- commandArgs(trailingOnly = TRUE)
  if (!(prog %in% commands)) {
    if (length(args) >= 1 && args[[1]] %in% commands) {
      prog <- args[[1]]
      args <- args[-1]
    } else {
      stop("unknown scrnaseq-r helper command: ", prog, call. = FALSE)
    }
  }
  switch(
    prog,
    "scrnaseq-r-import" = cmd_import(args),
    "scrnaseq-r-qc" = cmd_qc(args),
    "scrnaseq-r-filter" = cmd_filter(args),
    "scrnaseq-r-analysis" = cmd_analysis(args),
    "scrnaseq-r-marker" = cmd_marker(args),
    "scrnaseq-r-annotate" = cmd_annotate(args),
    "scrnaseq-r-summarize" = cmd_summarize(args),
    "scrnaseq-r-versions" = cmd_versions(args)
  )
}

current_program <- function() {
  all_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", all_args, value = TRUE)
  if (length(file_arg) == 0) {
    return(basename(all_args[[1]]))
  }
  basename(sub("^--file=", "", file_arg[[1]]))
}

parse_options <- function(args, flags = character(), multi = character()) {
  opts <- list()
  positional <- character()
  i <- 1
  while (i <= length(args)) {
    arg <- args[[i]]
    if (!startsWith(arg, "--")) {
      positional <- c(positional, arg)
      i <- i + 1
      next
    }
    raw <- sub("^--", "", arg)
    if (grepl("=", raw, fixed = TRUE)) {
      parts <- strsplit(raw, "=", fixed = TRUE)[[1]]
      key <- parts[[1]]
      value <- paste(parts[-1], collapse = "=")
      i <- i + 1
    } else {
      key <- raw
      if (key %in% flags) {
        value <- TRUE
        i <- i + 1
      } else {
        if (i == length(args) || startsWith(args[[i + 1]], "--")) {
          stop("missing value for --", key, call. = FALSE)
        }
        value <- args[[i + 1]]
        i <- i + 2
      }
    }
    if (key %in% multi) {
      opts[[key]] <- c(opts[[key]], value)
    } else {
      opts[[key]] <- value
    }
  }
  opts[[".positional"]] <- positional
  opts
}

has_help <- function(args) any(args %in% c("-h", "--help"))

required <- function(opts, key) {
  value <- opts[[key]]
  if (is.null(value) || identical(value, "")) {
    stop("missing required --", key, call. = FALSE)
  }
  value
}

as_int <- function(value, key) {
  if (is.null(value) || identical(value, "")) {
    return(NULL)
  }
  parsed <- suppressWarnings(as.integer(value))
  if (is.na(parsed)) {
    stop("invalid integer for --", key, ": ", value, call. = FALSE)
  }
  parsed
}

as_num <- function(value, key) {
  if (is.null(value) || identical(value, "")) {
    return(NULL)
  }
  parsed <- suppressWarnings(as.numeric(value))
  if (is.na(parsed)) {
    stop("invalid number for --", key, ": ", value, call. = FALSE)
  }
  parsed
}

as_bool <- function(value, default = FALSE) {
  if (is.null(value)) {
    return(default)
  }
  if (isTRUE(value)) {
    return(TRUE)
  }
  tolower(value) %in% c("1", "true", "yes", "y", "on")
}

choice <- function(value, key, allowed) {
  if (!(value %in% allowed)) {
    stop("--", key, " must be one of: ", paste(allowed, collapse = ", "), call. = FALSE)
  }
  value
}

prepare_outdir <- function(path, force = FALSE) {
  if (dir.exists(path)) {
    existing <- list.files(path, all.files = TRUE, no.. = TRUE)
    if (length(existing) > 0) {
      if (!force) {
        stop("output directory already exists and is not empty: ", path, call. = FALSE)
      }
      unlink(path, recursive = TRUE, force = TRUE)
    }
  }
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

mkdir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

write_tsv <- function(x, path) {
  mkdir(dirname(path))
  data.table::fwrite(as.data.frame(x), path, sep = "\t", quote = FALSE, na = "NA")
}

cat_tsv <- function(x) {
  x <- as.data.frame(x)
  cat(paste(colnames(x), collapse = "\t"), "\n", sep = "")
  if (nrow(x) == 0) {
    return(invisible(NULL))
  }
  for (i in seq_len(nrow(x))) {
    cat(paste(vapply(x[i, , drop = FALSE], as.character, character(1)), collapse = "\t"), "\n", sep = "")
  }
}

read_tsv <- function(path) {
  as.data.frame(data.table::fread(path, sep = "\t", data.table = FALSE, na.strings = c("", "NA")))
}

now_iso <- function() {
  format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
}

write_common_files <- function(outdir, command, opts) {
  write_tsv(component_versions(), file.path(outdir, "versions.tsv"))
  opts[[".positional"]] <- NULL
  manifest <- list(
    app = APP_NAME,
    app_version = APP_VERSION,
    command = command,
    created_at = now_iso(),
    parameters = lapply(opts[order(names(opts))], as.character)
  )
  jsonlite::write_json(manifest, file.path(outdir, "run.manifest.json"), auto_unbox = TRUE, pretty = TRUE)
}

component_versions <- function() {
  pkgs <- c(
    "scrnaseq-r" = APP_VERSION,
    "R" = paste(R.version$major, R.version$minor, sep = "."),
    "Seurat" = pkg_version_or_missing("Seurat"),
    "SeuratObject" = pkg_version_or_missing("SeuratObject"),
    "Matrix" = pkg_version_or_missing("Matrix"),
    "data.table" = pkg_version_or_missing("data.table"),
    "jsonlite" = pkg_version_or_missing("jsonlite"),
    "ggplot2" = pkg_version_or_missing("ggplot2"),
    "patchwork" = pkg_version_or_missing("patchwork"),
    "cowplot" = pkg_version_or_missing("cowplot"),
    "pheatmap" = pkg_version_or_missing("pheatmap"),
    "hdf5r" = pkg_version_or_missing("hdf5r"),
    "SingleCellExperiment" = pkg_version_or_missing("SingleCellExperiment"),
    "glmGamPoi" = pkg_version_or_missing("glmGamPoi"),
    "MAST" = pkg_version_or_missing("MAST"),
    "harmony" = pkg_version_or_missing("harmony")
  )
  data.frame(component = names(pkgs), version = unname(pkgs), row.names = NULL)
}

pkg_version_or_missing <- function(pkg) {
  tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) "MISSING")
}

load_seurat_runtime <- function(include_ggplot = TRUE) {
  suppressPackageStartupMessages({
    library(Seurat)
    if (include_ggplot) {
      library(ggplot2)
    }
  })
}

save_plot_pair <- function(plot, prefix, width = 7, height = 5) {
  mkdir(dirname(prefix))
  ggplot2::ggsave(paste0(prefix, ".png"), plot, width = width, height = height, dpi = 150)
  ggplot2::ggsave(paste0(prefix, ".pdf"), plot, width = width, height = height)
}

get_counts <- function(obj) {
  assay <- Seurat::DefaultAssay(obj)
  tryCatch(
    Seurat::GetAssayData(obj, assay = assay, layer = "counts"),
    error = function(e) Seurat::GetAssayData(obj, assay = assay, slot = "counts")
  )
}

sanitize_metadata <- function(meta) {
  meta <- as.data.frame(meta)
  meta$cell_id <- rownames(meta)
  rownames(meta) <- NULL
  cols <- c("cell_id", setdiff(colnames(meta), "cell_id"))
  meta[, cols, drop = FALSE]
}

feature_metrics <- function(counts, mito_prefixes = DEFAULT_MITO_PREFIXES) {
  detected <- Matrix::rowSums(counts > 0)
  totals <- Matrix::rowSums(counts)
  genes <- rownames(counts)
  is_mito <- rep(FALSE, length(genes))
  for (prefix in mito_prefixes) {
    is_mito <- is_mito | startsWith(genes, prefix)
  }
  data.frame(
    gene_id = genes,
    total_counts = as.numeric(totals),
    detected_cells = as.integer(detected),
    mitochondrial = is_mito,
    row.names = NULL
  )
}

cell_metrics <- function(obj, mito_prefixes = DEFAULT_MITO_PREFIXES) {
  counts <- get_counts(obj)
  totals <- Matrix::colSums(counts)
  detected <- Matrix::colSums(counts > 0)
  genes <- rownames(counts)
  is_mito <- rep(FALSE, length(genes))
  for (prefix in mito_prefixes) {
    is_mito <- is_mito | startsWith(genes, prefix)
  }
  mito_counts <- if (any(is_mito)) Matrix::colSums(counts[is_mito, , drop = FALSE]) else rep(0, ncol(counts))
  pct <- ifelse(totals > 0, as.numeric(mito_counts) / as.numeric(totals) * 100, 0)
  data.frame(
    cell_id = colnames(counts),
    nCount_RNA = as.numeric(totals),
    nFeature_RNA = as.integer(detected),
    percent.mt = pct,
    row.names = NULL
  )
}

read_marker_table <- function(path) {
  df <- read_tsv(path)
  lower <- tolower(colnames(df))
  colnames(df) <- lower
  if (!("gene" %in% colnames(df))) {
    stop("marker table must contain a gene column", call. = FALSE)
  }
  df
}

first_existing_column <- function(df, choices) {
  hits <- choices[choices %in% colnames(df)]
  if (length(hits) == 0) NULL else hits[[1]]
}

help_import <- function() cat(
"Import 10x matrix, 10x H5, or Seurat RDS into TAFFISH Seurat handoff files.

Usage:
  scrnaseq-r-import --matrix-dir DIR --sample-id NAME --outdir DIR [options]
  scrnaseq-r-import --matrix-h5 FILE --sample-id NAME --outdir DIR [options]
  scrnaseq-r-import --rds FILE --outdir DIR [options]

Options:
  --matrix-dir DIR        10x matrix directory.
  --matrix-h5 FILE        10x feature-barcode H5 file.
  --rds FILE              Existing Seurat RDS object.
  --metadata FILE         Optional cell metadata TSV.
  --sample-id NAME        Sample label when metadata is absent [default: sample].
  --sample-key NAME       Cell metadata sample column [default: sample].
  --condition-key NAME    Cell metadata condition column [default: condition].
  --batch-key NAME        Cell metadata batch column [default: batch].
  --outdir DIR            Output directory.
  --force                 Replace an existing non-empty output directory.
")

help_qc <- function() cat(
"Compute Seurat object QC metrics and review plots.

Usage:
  scrnaseq-r-qc --rds FILE --outdir DIR [options]

Options:
  --rds FILE              Input Seurat RDS object.
  --outdir DIR            Output directory.
  --mito-prefix PREFIX    Mitochondrial gene prefix; repeatable.
  --sample-key NAME       Cell metadata sample column [default: sample].
  --force                 Replace an existing non-empty output directory.
")

help_filter <- function() cat(
"Apply explicit scRNA-seq QC filtering thresholds.

Usage:
  scrnaseq-r-filter --rds FILE --outdir DIR [options]

Options:
  --rds FILE                    Input Seurat RDS with QC metrics.
  --outdir DIR                  Output directory.
  --config FILE                 Optional TSV with parameter and value columns.
  --min-features N              Minimum detected features per retained cell.
  --max-features N              Maximum detected features per retained cell.
  --max-mito-pct N              Maximum mitochondrial percentage.
  --min-cells-per-gene N        Minimum detected cells per retained gene.
  --force                       Replace an existing non-empty output directory.
")

help_analysis <- function() cat(
"Run a conservative Seurat analysis route.

Usage:
  scrnaseq-r-analysis --rds FILE --outdir DIR [options]

Options:
  --rds FILE                    Input filtered Seurat RDS.
  --outdir DIR                  Output directory.
  --normalization METHOD        log-normalize or sctransform [default: log-normalize].
  --n-variable-features N       Number of variable features [default: 2000].
  --dims N                      Requested PCA dimensions [default: 30].
  --neighbors-k N               Neighbor k parameter [default: 15].
  --resolution N                Clustering resolution [default: 0.8].
  --random-state N              Random seed [default: 0].
  --batch-key NAME              Batch metadata column [default: batch].
  --batch-method METHOD         none or harmony [default: none].
  --sample-key NAME             Sample metadata column [default: sample].
  --condition-key NAME          Condition metadata column [default: condition].
  --force                       Replace an existing non-empty output directory.
")

help_marker <- function() cat(
"Rank marker genes for Seurat clusters.

Usage:
  scrnaseq-r-marker --rds FILE --outdir DIR [options]

Options:
  --rds FILE                    Processed Seurat RDS.
  --outdir DIR                  Output directory.
  --cluster-column NAME         Cluster metadata column [default: seurat_clusters].
  --test METHOD                 wilcox or MAST [default: wilcox].
  --top-n N                     Top markers per cluster [default: 10].
  --min-pct N                   Minimum detection fraction [default: 0.1].
  --logfc-threshold N           Log fold-change threshold [default: 0.25].
  --force                       Replace an existing non-empty output directory.
")

help_annotate <- function() cat(
"Create simple candidate cluster annotations from labels or marker overlap.

Usage:
  scrnaseq-r-annotate --rds FILE --outdir DIR [options]

Options:
  --rds FILE                    Processed Seurat RDS.
  --outdir DIR                  Output directory.
  --markers FILE                cluster_markers.tsv from scrnaseq-r-marker.
  --marker-db FILE              TSV with cell_type and gene columns.
  --cluster-labels FILE         TSV with cluster and cell_type columns.
  --cluster-column NAME         Cluster metadata column [default: seurat_clusters].
  --force                       Replace an existing non-empty output directory.
")

help_summarize <- function() cat(
"Export Seurat object summary, cell metadata, and feature metadata.

Usage:
  scrnaseq-r-summarize --rds FILE --outdir DIR [options]

Options:
  --rds FILE                    Input Seurat RDS.
  --outdir DIR                  Output directory.
  --force                       Replace an existing non-empty output directory.
")

help_versions <- function() cat(
"Print bundled scRNA-seq R runtime versions.

Usage:
  scrnaseq-r-versions [--tsv]
")

cmd_versions <- function(args) {
  if (has_help(args)) {
    help_versions()
    return(invisible(NULL))
  }
  opts <- parse_options(args, flags = c("tsv"))
  versions <- component_versions()
  if (as_bool(opts[["tsv"]])) {
    cat_tsv(versions)
  } else {
    cat("scrnaseq-r ", APP_VERSION, "\n", sep = "")
    print(versions, row.names = FALSE)
  }
}

cmd_import <- function(args) {
  if (has_help(args)) {
    help_import()
    return(invisible(NULL))
  }
  load_seurat_runtime(include_ggplot = FALSE)
  opts <- parse_options(args, flags = c("force"))
  source_keys <- c("matrix-dir", "matrix-h5", "rds")
  present <- source_keys[vapply(source_keys, function(k) !is.null(opts[[k]]), logical(1))]
  if (length(present) != 1) {
    stop("exactly one of --matrix-dir, --matrix-h5, or --rds is required", call. = FALSE)
  }
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  sample_id <- ifelse(is.null(opts[["sample-id"]]), "sample", opts[["sample-id"]])
  sample_key <- ifelse(is.null(opts[["sample-key"]]), "sample", opts[["sample-key"]])
  condition_key <- ifelse(is.null(opts[["condition-key"]]), "condition", opts[["condition-key"]])
  batch_key <- ifelse(is.null(opts[["batch-key"]]), "batch", opts[["batch-key"]])

  if (!is.null(opts[["rds"]])) {
    obj <- readRDS(opts[["rds"]])
    source_type <- "seurat_rds"
  } else if (!is.null(opts[["matrix-dir"]])) {
    mat <- Seurat::Read10X(opts[["matrix-dir"]])
    if (is.list(mat)) {
      mat <- mat[[if ("Gene Expression" %in% names(mat)) "Gene Expression" else names(mat)[[1]]]]
    }
    obj <- Seurat::CreateSeuratObject(mat, project = sample_id, min.cells = 0, min.features = 0)
    source_type <- "10x_matrix_dir"
  } else {
    mat <- Seurat::Read10X_h5(opts[["matrix-h5"]])
    if (is.list(mat)) {
      mat <- mat[[if ("Gene Expression" %in% names(mat)) "Gene Expression" else names(mat)[[1]]]]
    }
    obj <- Seurat::CreateSeuratObject(mat, project = sample_id, min.cells = 0, min.features = 0)
    source_type <- "10x_h5"
  }

  if (!is.null(opts[["metadata"]])) {
    metadata <- read_tsv(opts[["metadata"]])
    cell_col <- first_existing_column(metadata, c("cell_barcode", "barcode", "cell", "cell_id"))
    if (is.null(cell_col)) {
      stop("metadata must contain one of: cell_barcode, barcode, cell, cell_id", call. = FALSE)
    }
    rownames(metadata) <- metadata[[cell_col]]
    matched <- intersect(colnames(obj), rownames(metadata))
    if (length(matched) != ncol(obj)) {
      missing <- setdiff(colnames(obj), rownames(metadata))
      stop("metadata is missing cells, first missing: ", paste(head(missing, 5), collapse = ", "), call. = FALSE)
    }
    metadata <- metadata[colnames(obj), setdiff(colnames(metadata), cell_col), drop = FALSE]
    obj <- Seurat::AddMetaData(obj, metadata)
  }
  if (!(sample_key %in% colnames(obj@meta.data))) {
    obj[[sample_key]] <- sample_id
  }
  if (!(condition_key %in% colnames(obj@meta.data))) {
    obj[[condition_key]] <- sample_id
  }
  if (!(batch_key %in% colnames(obj@meta.data))) {
    obj[[batch_key]] <- sample_id
  }

  counts <- get_counts(obj)
  saveRDS(obj, file.path(outdir, "seurat.raw.rds"))
  tables <- file.path(outdir, "tables")
  mkdir(tables)
  write_tsv(sanitize_metadata(obj@meta.data), file.path(tables, "cell_metadata.tsv"))
  write_tsv(data.frame(gene_id = rownames(counts), row.names = NULL), file.path(tables, "feature_metadata.tsv"))
  write_tsv(data.frame(
    source_type = source_type,
    cells = ncol(counts),
    features = nrow(counts),
    nonzero = length(counts@x),
    total_counts = sum(counts),
    default_assay = Seurat::DefaultAssay(obj)
  ), file.path(tables, "matrix_qc_probe.tsv"))
  write_tsv(data.frame(
    field = c("source_type", "cells", "features", "sample_key", "condition_key", "batch_key"),
    value = c(source_type, ncol(counts), nrow(counts), sample_key, condition_key, batch_key)
  ), file.path(tables, "input_summary.tsv"))
  write_common_files(outdir, "scrnaseq-r-import", opts)
}

cmd_qc <- function(args) {
  if (has_help(args)) {
    help_qc()
    return(invisible(NULL))
  }
  load_seurat_runtime()
  opts <- parse_options(args, flags = c("force"), multi = c("mito-prefix"))
  rds <- required(opts, "rds")
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  sample_key <- ifelse(is.null(opts[["sample-key"]]), "sample", opts[["sample-key"]])
  mito_prefixes <- if (is.null(opts[["mito-prefix"]])) DEFAULT_MITO_PREFIXES else opts[["mito-prefix"]]

  obj <- readRDS(rds)
  cmetrics <- cell_metrics(obj, mito_prefixes)
  rownames(cmetrics) <- cmetrics$cell_id
  obj <- Seurat::AddMetaData(obj, cmetrics[, c("nCount_RNA", "nFeature_RNA", "percent.mt"), drop = FALSE])
  counts <- get_counts(obj)
  fmetrics <- feature_metrics(counts, mito_prefixes)
  meta <- merge(cmetrics, sanitize_metadata(obj@meta.data), by = "cell_id", all.x = TRUE, suffixes = c("", ".meta"))
  saveRDS(obj, file.path(outdir, "seurat.qc.rds"))

  tables <- file.path(outdir, "tables")
  plots <- file.path(outdir, "plots")
  mkdir(tables)
  mkdir(plots)
  write_tsv(meta, file.path(tables, "qc_metrics_cells.tsv"))
  write_tsv(fmetrics, file.path(tables, "qc_metrics_genes.tsv"))
  suggested <- data.frame(
    parameter = c("min_features", "max_features", "max_mito_pct", "min_cells_per_gene"),
    suggested_value = c(
      max(1, floor(stats::quantile(cmetrics$nFeature_RNA, 0.01, names = FALSE))),
      max(cmetrics$nFeature_RNA),
      min(20, ceiling(stats::quantile(cmetrics$percent.mt, 0.99, names = FALSE))),
      3
    ),
    note = c(
      "advisory lower feature count threshold",
      "advisory upper feature count threshold",
      "advisory mitochondrial percentage threshold",
      "advisory gene detection threshold"
    )
  )
  write_tsv(suggested, file.path(tables, "suggested_thresholds.tsv"))
  write_tsv(data.frame(parameter = suggested$parameter, value = "", suggested_value = suggested$suggested_value), file.path(tables, "run_config.template.tsv"))
  summary <- data.frame(
    cells = ncol(counts),
    features = nrow(counts),
    median_counts = stats::median(cmetrics$nCount_RNA),
    median_features = stats::median(cmetrics$nFeature_RNA),
    median_mito_pct = stats::median(cmetrics$percent.mt)
  )
  write_tsv(summary, file.path(tables, "qc_summary.tsv"))
  if (sample_key %in% colnames(meta)) {
    sample_summary <- aggregate(cbind(nCount_RNA, nFeature_RNA, percent.mt) ~ get(sample_key), meta, stats::median)
    colnames(sample_summary)[[1]] <- sample_key
    sample_summary$cells <- as.integer(table(meta[[sample_key]])[as.character(sample_summary[[sample_key]])])
    write_tsv(sample_summary, file.path(tables, "sample_qc_summary.tsv"))
  }

  p1 <- ggplot(meta, aes(x = "cells", y = nFeature_RNA)) + geom_violin(fill = "#7aa6c2") + geom_jitter(width = 0.08, size = 0.7) + labs(x = NULL, y = "Detected genes")
  save_plot_pair(p1, file.path(plots, "qc_violin"), 5, 4)
  p2 <- ggplot(meta, aes(x = nCount_RNA, y = nFeature_RNA, color = percent.mt)) + geom_point(size = 1.4) + scale_color_viridis_c() + labs(x = "UMI counts", y = "Detected genes", color = "Mito %")
  save_plot_pair(p2, file.path(plots, "umi_gene_scatter"), 6, 5)
  p3 <- ggplot(meta, aes(x = percent.mt)) + geom_histogram(bins = 20, fill = "#c57b57", color = "white") + labs(x = "Mitochondrial percent", y = "Cells")
  save_plot_pair(p3, file.path(plots, "mito_distribution"), 6, 4)
  if (sample_key %in% colnames(meta)) {
    p4 <- ggplot(meta, aes(x = .data[[sample_key]], y = nFeature_RNA)) + geom_boxplot(fill = "#8fbf88") + labs(x = sample_key, y = "Detected genes")
    save_plot_pair(p4, file.path(plots, "sample_qc_summary"), 6, 4)
  }
  write_common_files(outdir, "scrnaseq-r-qc", opts)
}

config_value <- function(config, key) {
  if (is.null(config)) {
    return(NULL)
  }
  if (!all(c("parameter", "value") %in% colnames(config))) {
    stop("config must contain parameter and value columns", call. = FALSE)
  }
  hit <- config$value[config$parameter == key]
  if (length(hit) == 0 || is.na(hit[[1]]) || hit[[1]] == "") NULL else hit[[1]]
}

threshold_value <- function(opts, config, key, type) {
  raw <- opts[[gsub("_", "-", key)]]
  source <- "cli"
  if (is.null(raw)) {
    raw <- config_value(config, key)
    source <- "config"
  }
  value <- switch(type, int = as_int(raw, key), num = as_num(raw, key))
  list(value = value, source = if (is.null(value)) "unset" else source)
}

cmd_filter <- function(args) {
  if (has_help(args)) {
    help_filter()
    return(invisible(NULL))
  }
  load_seurat_runtime()
  opts <- parse_options(args, flags = c("force"))
  rds <- required(opts, "rds")
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  config <- if (!is.null(opts[["config"]])) read_tsv(opts[["config"]]) else NULL
  thresholds <- list(
    min_features = threshold_value(opts, config, "min_features", "int"),
    max_features = threshold_value(opts, config, "max_features", "int"),
    max_mito_pct = threshold_value(opts, config, "max_mito_pct", "num"),
    min_cells_per_gene = threshold_value(opts, config, "min_cells_per_gene", "int")
  )
  if (!any(vapply(thresholds, function(x) !is.null(x$value), logical(1)))) {
    stop("provide at least one filtering threshold or --config", call. = FALSE)
  }

  obj <- readRDS(rds)
  if (!("percent.mt" %in% colnames(obj@meta.data))) {
    cmetrics <- cell_metrics(obj)
    rownames(cmetrics) <- cmetrics$cell_id
    obj <- Seurat::AddMetaData(obj, cmetrics[, c("nCount_RNA", "nFeature_RNA", "percent.mt"), drop = FALSE])
  }
  meta <- obj@meta.data
  retain <- rep(TRUE, nrow(meta))
  if (!is.null(thresholds$min_features$value)) {
    retain <- retain & meta$nFeature_RNA >= thresholds$min_features$value
  }
  if (!is.null(thresholds$max_features$value)) {
    retain <- retain & meta$nFeature_RNA <= thresholds$max_features$value
  }
  if (!is.null(thresholds$max_mito_pct$value)) {
    retain <- retain & meta$percent.mt <= thresholds$max_mito_pct$value
  }
  retained_cells <- rownames(meta)[retain]
  removed_cells <- rownames(meta)[!retain]
  if (length(retained_cells) == 0) {
    stop("all cells removed by filtering thresholds", call. = FALSE)
  }
  before_cells <- ncol(obj)
  before_features <- nrow(obj)
  obj_filtered <- subset(obj, cells = retained_cells)
  if (!is.null(thresholds$min_cells_per_gene$value)) {
    counts <- get_counts(obj_filtered)
    detected <- Matrix::rowSums(counts > 0)
    retained_features <- rownames(counts)[detected >= thresholds$min_cells_per_gene$value]
    if (length(retained_features) == 0) {
      stop("all features removed by min_cells_per_gene", call. = FALSE)
    }
    obj_filtered <- subset(obj_filtered, features = retained_features)
  }
  after_cells <- ncol(obj_filtered)
  after_features <- nrow(obj_filtered)
  saveRDS(obj_filtered, file.path(outdir, "seurat.filtered.rds"))

  tables <- file.path(outdir, "tables")
  plots <- file.path(outdir, "plots")
  mkdir(tables)
  mkdir(plots)
  used <- data.frame(
    parameter = names(thresholds),
    value = vapply(thresholds, function(x) if (is.null(x$value)) "" else as.character(x$value), character(1)),
    source = vapply(thresholds, function(x) x$source, character(1)),
    row.names = NULL
  )
  write_tsv(used, file.path(tables, "config.used.tsv"))
  write_tsv(used, file.path(tables, "review_decisions.tsv"))
  write_tsv(data.frame(metric = c("cells_before", "cells_after", "features_before", "features_after"), value = c(before_cells, after_cells, before_features, after_features)), file.path(tables, "filter_summary.tsv"))
  write_tsv(data.frame(cell_id = retained_cells), file.path(tables, "retained_cells.tsv"))
  write_tsv(data.frame(cell_id = removed_cells), file.path(tables, "removed_cells.tsv"))
  write_tsv(data.frame(gene_id = rownames(obj_filtered)), file.path(tables, "retained_features.tsv"))
  write_tsv(data.frame(gene_id = setdiff(rownames(obj), rownames(obj_filtered))), file.path(tables, "removed_features.tsv"))
  plot_df <- data.frame(
    stage = rep(c("before", "after"), each = 2),
    entity = rep(c("cells", "features"), times = 2),
    count = c(before_cells, before_features, after_cells, after_features)
  )
  p <- ggplot(plot_df, aes(x = entity, y = count, fill = stage)) + geom_col(position = "dodge") + labs(x = NULL, y = "Count")
  save_plot_pair(p, file.path(plots, "filter_before_after"), 6, 4)
  write_common_files(outdir, "scrnaseq-r-filter", opts)
}

cmd_analysis <- function(args) {
  if (has_help(args)) {
    help_analysis()
    return(invisible(NULL))
  }
  load_seurat_runtime()
  opts <- parse_options(args, flags = c("force"))
  rds <- required(opts, "rds")
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  normalization <- choice(ifelse(is.null(opts[["normalization"]]), "log-normalize", opts[["normalization"]]), "normalization", c("log-normalize", "sctransform"))
  batch_method <- choice(ifelse(is.null(opts[["batch-method"]]), "none", opts[["batch-method"]]), "batch-method", c("none", "harmony"))
  n_variable <- ifelse(is.null(as_int(opts[["n-variable-features"]], "n-variable-features")), 2000, as_int(opts[["n-variable-features"]], "n-variable-features"))
  requested_dims <- ifelse(is.null(as_int(opts[["dims"]], "dims")), 30, as_int(opts[["dims"]], "dims"))
  neighbors_k <- ifelse(is.null(as_int(opts[["neighbors-k"]], "neighbors-k")), 15, as_int(opts[["neighbors-k"]], "neighbors-k"))
  resolution <- ifelse(is.null(as_num(opts[["resolution"]], "resolution")), 0.8, as_num(opts[["resolution"]], "resolution"))
  random_state <- ifelse(is.null(as_int(opts[["random-state"]], "random-state")), 0, as_int(opts[["random-state"]], "random-state"))
  sample_key <- ifelse(is.null(opts[["sample-key"]]), "sample", opts[["sample-key"]])
  condition_key <- ifelse(is.null(opts[["condition-key"]]), "condition", opts[["condition-key"]])
  batch_key <- ifelse(is.null(opts[["batch-key"]]), "batch", opts[["batch-key"]])
  set.seed(random_state)

  obj <- readRDS(rds)
  if (normalization == "sctransform") {
    method <- if (requireNamespace("glmGamPoi", quietly = TRUE)) "glmGamPoi" else "poisson"
    obj <- Seurat::SCTransform(obj, variable.features.n = min(n_variable, nrow(obj)), method = method, verbose = FALSE)
    if (length(Seurat::VariableFeatures(obj)) < 2) {
      Seurat::VariableFeatures(obj) <- rownames(obj)
      obj <- Seurat::ScaleData(obj, features = rownames(obj), verbose = FALSE)
    }
  } else {
    obj <- Seurat::NormalizeData(obj, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj, nfeatures = min(n_variable, nrow(obj)), verbose = FALSE)
    obj <- Seurat::ScaleData(obj, features = Seurat::VariableFeatures(obj), verbose = FALSE)
  }
  max_dims <- min(requested_dims, ncol(obj) - 1, length(Seurat::VariableFeatures(obj)) - 1)
  if (max_dims < 2) {
    stop("not enough cells/features for PCA with at least 2 dimensions", call. = FALSE)
  }
  dims_use <- seq_len(max_dims)
  obj <- Seurat::RunPCA(obj, npcs = max_dims, verbose = FALSE, seed.use = random_state)
  reduction_use <- "pca"
  if (batch_method == "harmony") {
    if (!(batch_key %in% colnames(obj@meta.data))) {
      stop("--batch-method harmony requires metadata column: ", batch_key, call. = FALSE)
    }
    if (length(unique(obj@meta.data[[batch_key]])) > 1) {
      obj <- harmony::RunHarmony(obj, group.by.vars = batch_key, reduction.use = "pca", dims.use = dims_use, verbose = FALSE)
      reduction_use <- "harmony"
    }
  }
  k_param <- max(1, min(neighbors_k, ncol(obj) - 1))
  obj <- Seurat::FindNeighbors(obj, reduction = reduction_use, dims = dims_use, k.param = k_param, verbose = FALSE)
  obj <- Seurat::FindClusters(obj, resolution = resolution, random.seed = random_state, verbose = FALSE)
  obj$cluster <- as.character(obj$seurat_clusters)
  obj <- Seurat::RunUMAP(obj, reduction = reduction_use, dims = dims_use, n.neighbors = max(2, min(30, ncol(obj) - 1)), seed.use = random_state, verbose = FALSE)

  saveRDS(obj, file.path(outdir, "seurat.analysis.rds"))
  tables <- file.path(outdir, "tables")
  plots <- file.path(outdir, "plots")
  mkdir(tables)
  mkdir(plots)
  write_tsv(data.frame(gene_id = Seurat::VariableFeatures(obj), rank = seq_along(Seurat::VariableFeatures(obj))), file.path(tables, "variable_features.tsv"))
  pca <- as.data.frame(Seurat::Embeddings(obj, "pca"))
  pca$cell_id <- rownames(pca)
  write_tsv(pca[, c("cell_id", setdiff(colnames(pca), "cell_id")), drop = FALSE], file.path(tables, "pca_embeddings.tsv"))
  umap <- as.data.frame(Seurat::Embeddings(obj, "umap"))
  umap$cell_id <- rownames(umap)
  write_tsv(umap[, c("cell_id", setdiff(colnames(umap), "cell_id")), drop = FALSE], file.path(tables, "umap_embeddings.tsv"))
  clusters <- data.frame(cell_id = rownames(obj@meta.data), cluster = as.character(obj$seurat_clusters), row.names = NULL)
  if (sample_key %in% colnames(obj@meta.data)) clusters[[sample_key]] <- obj@meta.data[[sample_key]]
  if (condition_key %in% colnames(obj@meta.data)) clusters[[condition_key]] <- obj@meta.data[[condition_key]]
  if (batch_key %in% colnames(obj@meta.data)) clusters[[batch_key]] <- obj@meta.data[[batch_key]]
  write_tsv(clusters, file.path(tables, "clusters.tsv"))
  comp <- as.data.frame(table(cluster = clusters$cluster, sample = if (sample_key %in% colnames(clusters)) clusters[[sample_key]] else "sample"))
  colnames(comp) <- c("cluster", "sample", "cells")
  write_tsv(comp, file.path(tables, "cluster_composition.tsv"))
  p1 <- Seurat::DimPlot(obj, reduction = "pca", group.by = "seurat_clusters") + ggplot2::labs(title = "PCA by cluster")
  save_plot_pair(p1, file.path(plots, "pca_by_cluster"), 6, 5)
  p2 <- Seurat::DimPlot(obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) + ggplot2::labs(title = "UMAP by cluster")
  save_plot_pair(p2, file.path(plots, "umap_by_cluster"), 6, 5)
  if (sample_key %in% colnames(obj@meta.data)) {
    p3 <- Seurat::DimPlot(obj, reduction = "umap", group.by = sample_key) + ggplot2::labs(title = "UMAP by sample")
    save_plot_pair(p3, file.path(plots, "umap_by_sample"), 6, 5)
  }
  write_common_files(outdir, "scrnaseq-r-analysis", opts)
}

cmd_marker <- function(args) {
  if (has_help(args)) {
    help_marker()
    return(invisible(NULL))
  }
  load_seurat_runtime()
  opts <- parse_options(args, flags = c("force"))
  rds <- required(opts, "rds")
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  cluster_col <- ifelse(is.null(opts[["cluster-column"]]), "seurat_clusters", opts[["cluster-column"]])
  test_method <- choice(ifelse(is.null(opts[["test"]]), "wilcox", opts[["test"]]), "test", c("wilcox", "MAST"))
  top_n <- ifelse(is.null(as_int(opts[["top-n"]], "top-n")), 10, as_int(opts[["top-n"]], "top-n"))
  min_pct <- ifelse(is.null(as_num(opts[["min-pct"]], "min-pct")), 0.1, as_num(opts[["min-pct"]], "min-pct"))
  logfc_threshold <- ifelse(is.null(as_num(opts[["logfc-threshold"]], "logfc-threshold")), 0.25, as_num(opts[["logfc-threshold"]], "logfc-threshold"))
  if (test_method == "MAST" && !requireNamespace("MAST", quietly = TRUE)) {
    stop("MAST marker testing requested but MAST is not installed", call. = FALSE)
  }
  obj <- readRDS(rds)
  if (!(cluster_col %in% colnames(obj@meta.data))) {
    stop("cluster column not found in object metadata: ", cluster_col, call. = FALSE)
  }
  Seurat::Idents(obj) <- obj@meta.data[[cluster_col]]
  markers <- Seurat::FindAllMarkers(
    obj,
    test.use = test_method,
    only.pos = TRUE,
    min.pct = min_pct,
    logfc.threshold = logfc_threshold,
    verbose = FALSE
  )
  markers <- as.data.frame(markers)
  if (!("gene" %in% colnames(markers))) {
    markers$gene <- rownames(markers)
  }
  fc_col <- first_existing_column(markers, c("avg_log2FC", "avg_logFC"))
  order_cols <- c("cluster", "p_val_adj", fc_col)
  order_cols <- order_cols[!is.null(order_cols) & order_cols %in% colnames(markers)]
  if (length(order_cols) > 0 && nrow(markers) > 0) {
    markers <- markers[do.call(order, markers[order_cols]), , drop = FALSE]
  }
  top_markers <- do.call(rbind, lapply(split(markers, markers$cluster), function(x) head(x, top_n)))
  if (is.null(top_markers)) {
    top_markers <- markers[0, , drop = FALSE]
  }
  saveRDS(obj, file.path(outdir, "seurat.marker.rds"))
  marker_dir <- file.path(outdir, "markers")
  plot_dir <- file.path(outdir, "plots")
  mkdir(marker_dir)
  mkdir(plot_dir)
  write_tsv(markers, file.path(marker_dir, "cluster_markers.tsv"))
  write_tsv(top_markers, file.path(marker_dir, "top_markers.tsv"))
  summary <- aggregate(gene ~ cluster, top_markers, function(x) paste(unique(x), collapse = ","))
  colnames(summary) <- c("cluster", "top_marker_genes")
  write_tsv(summary, file.path(marker_dir, "cluster_marker_summary.tsv"))
  genes <- unique(head(top_markers$gene, max(1, min(30, nrow(top_markers)))))
  if (length(genes) > 0) {
    p1 <- Seurat::DotPlot(obj, features = genes, group.by = cluster_col) + Seurat::RotatedAxis()
    save_plot_pair(p1, file.path(plot_dir, "marker_dotplot"), 8, 5)
    p2 <- tryCatch(Seurat::DoHeatmap(obj, features = genes, group.by = cluster_col) + Seurat::NoLegend(), error = function(e) NULL)
    if (!is.null(p2)) {
      save_plot_pair(p2, file.path(plot_dir, "marker_heatmap"), 8, 6)
    }
  }
  write_common_files(outdir, "scrnaseq-r-marker", opts)
}

cmd_annotate <- function(args) {
  if (has_help(args)) {
    help_annotate()
    return(invisible(NULL))
  }
  load_seurat_runtime()
  opts <- parse_options(args, flags = c("force"))
  rds <- required(opts, "rds")
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  cluster_col <- ifelse(is.null(opts[["cluster-column"]]), "seurat_clusters", opts[["cluster-column"]])
  obj <- readRDS(rds)
  if (!(cluster_col %in% colnames(obj@meta.data))) {
    stop("cluster column not found in object metadata: ", cluster_col, call. = FALSE)
  }
  clusters <- sort(unique(as.character(obj@meta.data[[cluster_col]])))
  annotation <- data.frame(cluster = clusters, candidate_cell_type = "Unknown", source = "none", score = 0, matched_genes = "", row.names = NULL)
  if (!is.null(opts[["cluster-labels"]])) {
    labels <- read_tsv(opts[["cluster-labels"]])
    if (!all(c("cluster", "cell_type") %in% colnames(labels))) {
      stop("cluster labels TSV must contain cluster and cell_type columns", call. = FALSE)
    }
    annotation <- merge(annotation[, c("cluster")], labels[, c("cluster", "cell_type")], by = "cluster", all.x = TRUE)
    annotation$candidate_cell_type <- ifelse(is.na(annotation$cell_type), "Unknown", annotation$cell_type)
    annotation$source <- "cluster_labels"
    annotation$score <- ifelse(annotation$candidate_cell_type == "Unknown", 0, 1)
    annotation$matched_genes <- ""
    annotation$cell_type <- NULL
  } else if (!is.null(opts[["markers"]]) && !is.null(opts[["marker-db"]])) {
    markers <- read_marker_table(opts[["markers"]])
    db <- read_marker_table(opts[["marker-db"]])
    if (!("cell_type" %in% colnames(db))) {
      stop("marker-db must contain cell_type and gene columns", call. = FALSE)
    }
    out <- lapply(clusters, function(cl) {
      genes <- unique(head(markers$gene[as.character(markers$cluster) == cl], 50))
      scores <- lapply(split(db$gene, db$cell_type), function(dbgenes) intersect(genes, unique(dbgenes)))
      counts <- vapply(scores, length, integer(1))
      if (length(counts) == 0 || max(counts) == 0) {
        return(data.frame(cluster = cl, candidate_cell_type = "Unknown", source = "marker_overlap", score = 0, matched_genes = ""))
      }
      best <- names(which.max(counts))
      data.frame(cluster = cl, candidate_cell_type = best, source = "marker_overlap", score = counts[[best]], matched_genes = paste(scores[[best]], collapse = ","))
    })
    annotation <- do.call(rbind, out)
  }
  obj$candidate_cell_type <- annotation$candidate_cell_type[match(as.character(obj@meta.data[[cluster_col]]), annotation$cluster)]
  saveRDS(obj, file.path(outdir, "seurat.annotated.rds"))
  ann_dir <- file.path(outdir, "annotation")
  plots <- file.path(outdir, "plots")
  mkdir(ann_dir)
  mkdir(plots)
  write_tsv(annotation, file.path(ann_dir, "cluster_annotation.tsv"))
  cell_ann <- data.frame(cell_id = rownames(obj@meta.data), cluster = as.character(obj@meta.data[[cluster_col]]), candidate_cell_type = obj$candidate_cell_type, row.names = NULL)
  write_tsv(cell_ann, file.path(ann_dir, "cell_annotation.tsv"))
  if ("umap" %in% names(obj@reductions)) {
    p <- Seurat::DimPlot(obj, reduction = "umap", group.by = "candidate_cell_type", label = TRUE) + ggplot2::labs(title = "Candidate annotation")
    save_plot_pair(p, file.path(plots, "umap_by_candidate_annotation"), 6, 5)
  }
  write_common_files(outdir, "scrnaseq-r-annotate", opts)
}

cmd_summarize <- function(args) {
  if (has_help(args)) {
    help_summarize()
    return(invisible(NULL))
  }
  load_seurat_runtime(include_ggplot = FALSE)
  opts <- parse_options(args, flags = c("force"))
  rds <- required(opts, "rds")
  outdir <- required(opts, "outdir")
  prepare_outdir(outdir, as_bool(opts[["force"]]))
  obj <- readRDS(rds)
  counts <- get_counts(obj)
  tables <- file.path(outdir, "tables")
  mkdir(tables)
  summary <- data.frame(
    metric = c("cells", "features", "assays", "reductions", "default_assay", "metadata_columns"),
    value = c(
      ncol(obj),
      nrow(obj),
      paste(names(obj@assays), collapse = ","),
      paste(names(obj@reductions), collapse = ","),
      Seurat::DefaultAssay(obj),
      paste(colnames(obj@meta.data), collapse = ",")
    )
  )
  write_tsv(summary, file.path(tables, "seurat_summary.tsv"))
  write_tsv(sanitize_metadata(obj@meta.data), file.path(tables, "cell_metadata.tsv"))
  write_tsv(feature_metrics(counts), file.path(tables, "feature_metadata.tsv"))
  if ("seurat_clusters" %in% colnames(obj@meta.data)) {
    write_tsv(data.frame(cell_id = rownames(obj@meta.data), cluster = as.character(obj$seurat_clusters), row.names = NULL), file.path(tables, "clusters.tsv"))
  }
  write_common_files(outdir, "scrnaseq-r-summarize", opts)
}

tryCatch(main(), error = function(e) {
  message("ERROR: ", conditionMessage(e))
  quit(status = 1)
})
