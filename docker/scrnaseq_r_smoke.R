#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[[1]] else "/tmp/taf-scrnaseq-r-smoke"
unlink(out, recursive = TRUE, force = TRUE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

run <- function(cmd, args) {
  message("+ ", cmd, " ", paste(args, collapse = " "))
  result <- system2(cmd, args, stdout = TRUE, stderr = TRUE)
  status <- attr(result, "status")
  if (!is.null(status) && status != 0) {
    writeLines(result)
    stop(cmd, " failed with status ", status, call. = FALSE)
  }
  invisible(result)
}

must_exist <- function(path) {
  if (!file.exists(path) || file.info(path)$size <= 0) {
    stop("missing expected output: ", path, call. = FALSE)
  }
}

matrix_dir <- file.path(out, "tenx")
dir.create(matrix_dir, recursive = TRUE, showWarnings = FALSE)
gzip_file <- function(path) {
  input <- file(path, "rb")
  output <- gzfile(paste0(path, ".gz"), "wb")
  repeat {
    chunk <- readBin(input, what = "raw", n = 65536)
    if (length(chunk) == 0) {
      break
    }
    writeBin(chunk, output)
  }
  close(input)
  close(output)
  unlink(path)
}

genes <- c("GeneA", "GeneB", "GeneC", "GeneD", "GeneE", "GeneF", "MT-GeneG", "RPL1")
cells <- paste0("cell", sprintf("%02d", seq_len(12)))
counts <- matrix(0, nrow = length(genes), ncol = length(cells), dimnames = list(genes, cells))
counts[1, 1:6] <- c(12, 11, 10, 12, 9, 11)
counts[2, 1:6] <- c(9, 8, 8, 9, 7, 8)
counts[3, 1:6] <- c(3, 2, 4, 2, 3, 2)
counts[4, 7:12] <- c(11, 12, 10, 11, 9, 12)
counts[5, 7:12] <- c(8, 9, 7, 8, 7, 9)
counts[6, 7:12] <- c(2, 3, 2, 4, 2, 3)
counts[7, ] <- c(1, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 1)
counts[8, ] <- c(2, 2, 2, 1, 2, 1, 2, 2, 2, 1, 2, 1)
invisible(Matrix::writeMM(Matrix(counts, sparse = TRUE), file.path(matrix_dir, "matrix.mtx")))
write.table(data.frame(genes, genes, "Gene Expression"), file.path(matrix_dir, "features.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(cells, file.path(matrix_dir, "barcodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
gzip_file(file.path(matrix_dir, "matrix.mtx"))
gzip_file(file.path(matrix_dir, "features.tsv"))
gzip_file(file.path(matrix_dir, "barcodes.tsv"))

metadata <- data.frame(
  cell_barcode = cells,
  sample = "smoke",
  condition = rep(c("A", "B"), each = 6),
  batch = rep(c("batch1", "batch2"), times = 6)
)
metadata_file <- file.path(out, "cells.tsv")
write.table(metadata, metadata_file, sep = "\t", quote = FALSE, row.names = FALSE)

marker_db <- data.frame(
  cell_type = c("TypeA", "TypeA", "TypeB", "TypeB"),
  gene = c("GeneA", "GeneB", "GeneD", "GeneE")
)
marker_db_file <- file.path(out, "marker_genes.tsv")
write.table(marker_db, marker_db_file, sep = "\t", quote = FALSE, row.names = FALSE)

run("scrnaseq-r-versions", c("--tsv"))
run("scrnaseq-r-import", c("--matrix-dir", matrix_dir, "--metadata", metadata_file, "--sample-id", "smoke", "--outdir", file.path(out, "import")))
run("scrnaseq-r-qc", c("--rds", file.path(out, "import", "seurat.raw.rds"), "--outdir", file.path(out, "qc")))
run("scrnaseq-r-filter", c("--rds", file.path(out, "qc", "seurat.qc.rds"), "--min-features", "2", "--max-mito-pct", "50", "--min-cells-per-gene", "1", "--outdir", file.path(out, "filter")))
run("scrnaseq-r-analysis", c("--rds", file.path(out, "filter", "seurat.filtered.rds"), "--dims", "3", "--neighbors-k", "3", "--resolution", "0.3", "--outdir", file.path(out, "analysis")))
run("scrnaseq-r-marker", c("--rds", file.path(out, "analysis", "seurat.analysis.rds"), "--top-n", "3", "--min-pct", "0", "--logfc-threshold", "0", "--outdir", file.path(out, "marker")))
run("scrnaseq-r-annotate", c("--rds", file.path(out, "analysis", "seurat.analysis.rds"), "--markers", file.path(out, "marker", "markers", "cluster_markers.tsv"), "--marker-db", marker_db_file, "--outdir", file.path(out, "annotation")))
run("scrnaseq-r-summarize", c("--rds", file.path(out, "analysis", "seurat.analysis.rds"), "--outdir", file.path(out, "summary")))

checks <- c(
  file.path(out, "import", "seurat.raw.rds"),
  file.path(out, "import", "tables", "input_summary.tsv"),
  file.path(out, "qc", "tables", "qc_metrics_cells.tsv"),
  file.path(out, "qc", "plots", "qc_violin.png"),
  file.path(out, "filter", "seurat.filtered.rds"),
  file.path(out, "filter", "tables", "filter_summary.tsv"),
  file.path(out, "analysis", "seurat.analysis.rds"),
  file.path(out, "analysis", "tables", "clusters.tsv"),
  file.path(out, "analysis", "plots", "umap_by_cluster.png"),
  file.path(out, "marker", "markers", "cluster_markers.tsv"),
  file.path(out, "marker", "markers", "top_markers.tsv"),
  file.path(out, "marker", "plots", "marker_dotplot.png"),
  file.path(out, "annotation", "annotation", "cluster_annotation.tsv"),
  file.path(out, "annotation", "seurat.annotated.rds"),
  file.path(out, "summary", "tables", "seurat_summary.tsv"),
  file.path(out, "summary", "run.manifest.json")
)
invisible(lapply(checks, must_exist))
message("scrnaseq-r smoke ok")
