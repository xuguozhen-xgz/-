#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(Seurat)
  library(tidyverse)
  library(patchwork)
  library(future)
})

option_list <- list(
  make_option(c("-i", "--input"), type = "character", help = "Comma-separated 10x matrix directories, for example filtered_feature_bc_matrix paths."),
  make_option(c("-s", "--sample-id"), type = "character", help = "Comma-separated sample IDs matching --input."),
  make_option(c("-c", "--condition"), type = "character", default = NULL, help = "Optional comma-separated condition labels matching --input."),
  make_option(c("-o", "--output-dir"), type = "character", default = "outputs/10x_seurat", help = "Output directory [default: %default]."),
  make_option("--min-features", type = "integer", default = 200, help = "Minimum detected genes/features per cell [default: %default]."),
  make_option("--max-features", type = "integer", default = 7500, help = "Maximum detected genes/features per cell [default: %default]."),
  make_option("--max-mito", type = "double", default = 20, help = "Maximum mitochondrial percentage per cell [default: %default]."),
  make_option("--dims", type = "character", default = "1:30", help = "PCA dimensions for UMAP/neighbors/clustering, e.g. 1:30 or 1,2,3 [default: %default]."),
  make_option("--resolution", type = "double", default = 0.5, help = "Seurat clustering resolution [default: %default]."),
  make_option("--reference-sample", type = "character", default = NULL, help = "Optional sample ID to use as the reference object for integration anchors."),
  make_option("--doublet-removal", action = "store_true", default = FALSE, help = "Run scDblFinder doublet calling/removal when available [default: %default]."),
  make_option("--seed", type = "integer", default = 1234, help = "Random seed [default: %default]."),
  make_option("--workers", type = "integer", default = 1, help = "Number of future workers [default: %default].")
)

parse_dims <- function(value) {
  value <- gsub("\\s+", "", value)
  if (grepl("^\\d+:\\d+$", value)) {
    bounds <- as.integer(strsplit(value, ":")[[1]])
    return(seq(bounds[1], bounds[2]))
  }
  as.integer(strsplit(value, ",")[[1]])
}

split_arg <- function(value, option_name) {
  if (is.null(value) || value == "") {
    stop(option_name, " is required", call. = FALSE)
  }
  strsplit(value, ",")[[1]] |> trimws()
}

read_10x_as_seurat <- function(input_dir, sample_id, condition = NA_character_) {
  counts <- Read10X(data.dir = input_dir)
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      counts <- counts[[1]]
    }
  }

  object <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3
  )
  object <- RenameCells(object, add.cell.id = sample_id)
  object$sample_id <- sample_id
  object$condition <- condition
  object$barcode <- sub(paste0("^", sample_id, "_"), "", Cells(object))
  object$percent_mito <- PercentageFeatureSet(object, pattern = "^(MT-|mt-)")
  object
}

save_plot <- function(plot, file, width = 10, height = 7) {
  ggsave(file, plot = plot, width = width, height = height, units = "in", dpi = 300)
}

main <- function() {
  opt <- parse_args(OptionParser(option_list = option_list))
  set.seed(opt$seed)
  if (opt$workers > 1) {
    plan(multisession, workers = opt$workers)
  } else {
    plan(sequential)
  }

  input_dirs <- split_arg(opt$input, "--input")
  sample_ids <- split_arg(opt$sample_id, "--sample-id")
  if (length(input_dirs) != length(sample_ids)) {
    stop("--input and --sample-id must contain the same number of entries", call. = FALSE)
  }

  conditions <- if (is.null(opt$condition)) {
    rep(NA_character_, length(sample_ids))
  } else {
    split_arg(opt$condition, "--condition")
  }
  if (length(conditions) != length(sample_ids)) {
    stop("--condition must contain the same number of entries as --sample-id", call. = FALSE)
  }

  dims <- parse_dims(opt$dims)
  dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
  qc_dir <- file.path(opt$output_dir, "qc")
  plot_dir <- file.path(opt$output_dir, "plots")
  dir.create(qc_dir, showWarnings = FALSE)
  dir.create(plot_dir, showWarnings = FALSE)

  message("Reading 10x matrices...")
  objects <- purrr::pmap(
    list(input_dirs, sample_ids, conditions),
    read_10x_as_seurat
  ) |> set_names(sample_ids)

  qc_before <- purrr::imap_dfr(objects, function(object, sample_id) {
    object@meta.data |>
      as_tibble(rownames = "cell") |>
      mutate(sample_id = sample_id, qc_stage = "before_filter")
  })

  qc_plot_before <- qc_before |>
    pivot_longer(c(nFeature_RNA, nCount_RNA, percent_mito), names_to = "metric", values_to = "value") |>
    ggplot(aes(x = sample_id, y = value)) +
    geom_violin(fill = "grey85", color = "grey30", linewidth = 0.2) +
    geom_boxplot(width = 0.12, outlier.size = 0.2) +
    facet_wrap(~metric, scales = "free_y") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(qc_plot_before, file.path(qc_dir, "qc_before_filtering.png"))

  message("Filtering cells...")
  objects <- purrr::map(objects, function(object) {
    subset(
      object,
      subset = nFeature_RNA >= opt$min_features &
        nFeature_RNA <= opt$max_features &
        percent_mito <= opt$max_mito
    )
  })

  qc_after <- purrr::imap_dfr(objects, function(object, sample_id) {
    object@meta.data |>
      as_tibble(rownames = "cell") |>
      mutate(sample_id = sample_id, qc_stage = "after_filter")
  })

  qc_summary <- bind_rows(qc_before, qc_after) |>
    group_by(qc_stage, sample_id, condition) |>
    summarise(
      n_cells = n(),
      median_n_features = median(nFeature_RNA),
      median_n_counts = median(nCount_RNA),
      median_percent_mito = median(percent_mito),
      .groups = "drop"
    )
  write_csv(qc_summary, file.path(qc_dir, "qc_summary.csv"))

  qc_plot_after <- qc_after |>
    pivot_longer(c(nFeature_RNA, nCount_RNA, percent_mito), names_to = "metric", values_to = "value") |>
    ggplot(aes(x = sample_id, y = value)) +
    geom_violin(fill = "#cfe8f3", color = "grey30", linewidth = 0.2) +
    geom_boxplot(width = 0.12, outlier.size = 0.2) +
    facet_wrap(~metric, scales = "free_y") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(qc_plot_after, file.path(qc_dir, "qc_after_filtering.png"))

  message("Normalizing and finding variable features...")
  objects <- purrr::map(objects, function(object) {
    object |>
      NormalizeData(verbose = FALSE) |>
      FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  })

  if (length(objects) > 1) {
    message("Integrating samples with Seurat anchors...")
    reference <- NULL
    if (!is.null(opt$reference_sample)) {
      reference <- match(opt$reference_sample, names(objects))
      if (is.na(reference)) {
        stop("--reference-sample must match one of the --sample-id values", call. = FALSE)
      }
    }
    anchors <- FindIntegrationAnchors(object.list = objects, reference = reference, dims = dims)
    object <- IntegrateData(anchorset = anchors, dims = dims)
    DefaultAssay(object) <- "integrated"
    object <- object |>
      ScaleData(verbose = FALSE) |>
      RunPCA(npcs = max(dims), verbose = FALSE)
  } else {
    object <- objects[[1]]
    DefaultAssay(object) <- "RNA"
    object <- object |>
      ScaleData(verbose = FALSE) |>
      RunPCA(npcs = max(dims), verbose = FALSE)
  }

  message("Running UMAP and clustering...")
  object <- object |>
    RunUMAP(dims = dims, verbose = FALSE) |>
    FindNeighbors(dims = dims, verbose = FALSE) |>
    FindClusters(resolution = opt$resolution, verbose = FALSE)

  if (opt$doublet_removal) {
    if (!requireNamespace("scDblFinder", quietly = TRUE) || !requireNamespace("SingleCellExperiment", quietly = TRUE)) {
      warning("scDblFinder or SingleCellExperiment is not installed; skipping doublet removal")
    } else {
      message("Calling doublets with scDblFinder...")
      sce <- as.SingleCellExperiment(object, assay = "RNA")
      sce <- scDblFinder::scDblFinder(sce, samples = "sample_id", verbose = TRUE)
      doublet_metadata <- as.data.frame(SingleCellExperiment::colData(sce)) |>
        select(starts_with("scDblFinder"))
      object <- AddMetaData(object, doublet_metadata)
      object <- subset(object, subset = scDblFinder.class == "singlet")
      object <- object |>
        RunUMAP(dims = dims, verbose = FALSE) |>
        FindNeighbors(dims = dims, verbose = FALSE) |>
        FindClusters(resolution = opt$resolution, verbose = FALSE)
    }
  }

  message("Writing plots and marker tables...")
  save_plot(DimPlot(object, group.by = "sample_id") + ggtitle("UMAP by sample"), file.path(plot_dir, "umap_by_sample.png"))
  if (!all(is.na(object$condition))) {
    save_plot(DimPlot(object, group.by = "condition") + ggtitle("UMAP by condition"), file.path(plot_dir, "umap_by_condition.png"))
  }
  save_plot(DimPlot(object, group.by = "seurat_clusters", label = TRUE) + ggtitle("UMAP by cluster"), file.path(plot_dir, "umap_by_cluster.png"))

  DefaultAssay(object) <- "RNA"
  object <- NormalizeData(object, verbose = FALSE)
  markers <- FindAllMarkers(
    object,
    assay = "RNA",
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )
  write_csv(markers, file.path(opt$output_dir, "cluster_markers.csv"))

  cluster_counts <- object@meta.data |>
    as_tibble(rownames = "cell") |>
    count(sample_id, condition, seurat_clusters, name = "n_cells") |>
    group_by(sample_id) |>
    mutate(fraction = n_cells / sum(n_cells)) |>
    ungroup()
  write_csv(cluster_counts, file.path(opt$output_dir, "cluster_counts.csv"))

  saveRDS(object, file.path(opt$output_dir, "seurat_final.rds"))
  saveRDS(objects, file.path(opt$output_dir, "seurat_filtered_samples.rds"))
  message("Done. Outputs written to: ", normalizePath(opt$output_dir))
}

main()
