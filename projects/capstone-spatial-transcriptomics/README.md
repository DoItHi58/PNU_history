# Capstone Project: Deep Learning-Based Spatial Transcriptomics Segmentation

## Overview

This capstone project, **Law of Biology**, explored tumor microenvironment segmentation using spatial transcriptomics data. The workflow starts from 10x Visium-style raw matrices and tissue-position files, performs quality control and highly variable gene selection, constructs spatial neighborhood graphs, trains a graph-attention representation model, and provides a Streamlit viewer for spatial domain interpretation.

## Problem

Spatial transcriptomics preserves both gene expression and tissue location. The project goal was to use that structure to identify tumor, stromal, epithelial, immune, and tumor-adjacent regions more precisely than expression-only clustering.

## Workflow

1. Load raw 10x feature-barcode matrices and tissue position files.
2. Keep in-tissue spots and apply QC filters.
3. Normalize counts, log-transform expression, select HVGs, and run PCA/Leiden/UMAP.
4. Build Delaunay spatial-neighborhood graphs with Squidpy.
5. Train a GATv2-based encoder with contrastive augmentation and cross-sample alignment.
6. Save integrated `.h5ad` outputs and inspect domains in a Streamlit app.

## Repository Contents

```text
.
├─ src/
│  ├─ preprocess.py
│  ├─ train.py
│  └─ app.py
├─ figures/
│  ├─ final-qc-violin.png
│  ├─ umap-domains.png
│  ├─ spatial-domains.png
│  └─ deg-dotplot.png
├─ reports/
│  └─ data-preparation-and-preprocessing.pdf
├─ data/
│  └─ README.md
└─ requirements.txt
```

## Code

### 1. Preprocess a sample

```bash
python src/preprocess.py \
  --sample GSM6505133 \
  --matrix-h5 data/raw/GSM6505133_DonorA_FFPE-probes_raw_feature_bc_matrix.h5 \
  --positions data/raw/GSM6505133_DonorA_FFPE-probes_tissue_positions_list.csv.gz \
  --output data/processed/processed_GSM6505133.h5ad \
  --figures-dir figures/preprocessing
```

### 2. Train the GAT model

```bash
python src/train.py \
  --inputs data/processed/processed_GSM6505133.h5ad data/processed/processed_GSM6505134.h5ad data/processed/processed_GSM6505135.h5ad \
  --output-dir outputs/gat
```

### 3. Run the Streamlit viewer

```bash
streamlit run src/app.py
```

Upload an integrated `.h5ad` file from the training output. Optional histology image and scale-factor JSON files can be uploaded when available.

## Selected Figures

![Final QC violin plot](figures/final-qc-violin.png)

![UMAP domains](figures/umap-domains.png)

![Spatial domains](figures/spatial-domains.png)

![DEG dotplot](figures/deg-dotplot.png)

## Public Data Policy

Raw 10x matrices, processed `.h5ad` files, and model checkpoints are intentionally excluded from this repository because they are large and should be managed separately. The `data/README.md` file documents the expected local layout.

## My Role

- Organized the preprocessing pipeline for spatial transcriptomics samples.
- Built spatial graph construction and model-input preparation steps.
- Implemented a GAT-based training script for integrated spatial representation learning.
- Built a Streamlit viewer for spatial domain visualization and marker-gene interpretation.
