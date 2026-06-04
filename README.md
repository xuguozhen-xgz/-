# R / Seurat environment

This repository contains Seurat-based R scripts for single-nucleus/single-cell RNA-seq analysis. The current repository now includes a Docker environment because the base execution environment used for review may not have `R` or `Rscript` installed.

## Build the R + Seurat image

```bash
docker build -t snrna-seurat:4.4.2 .
```

## Run the complete 10x analysis script

For a single 10x Cell Ranger output directory containing `filtered_feature_bc_matrix/`:

```bash
docker run --rm -v "$PWD":/analysis -v /path/to/cellranger_out:/data:ro snrna-seurat:4.4.2 \
  Rscript scripts/10x_seurat_analysis.R \
    --input /data/filtered_feature_bc_matrix \
    --sample-id sample_01 \
    --output-dir /analysis/outputs/sample_01
```

For multiple samples, pass comma-separated values. `--input`, `--sample-id`, and optional `--condition` must have the same length:

```bash
docker run --rm -v "$PWD":/analysis -v /path/to/project:/data:ro snrna-seurat:4.4.2 \
  Rscript scripts/10x_seurat_analysis.R \
    --input /data/sample_a/filtered_feature_bc_matrix,/data/sample_b/filtered_feature_bc_matrix \
    --sample-id sample_a,sample_b \
    --condition control,treated \
    --output-dir /analysis/outputs/two_sample_demo
```

The script writes QC plots, UMAP plots, cluster marker CSV files, and final Seurat RDS objects into the selected output directory.
