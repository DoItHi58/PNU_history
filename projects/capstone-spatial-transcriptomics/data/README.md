# Data Directory

This repository does not track raw matrices, processed AnnData files, or model checkpoints.

Expected local layout:

```text
data/
├─ raw/
│  ├─ GSM6505133_DonorA_FFPE-probes_raw_feature_bc_matrix.h5
│  ├─ GSM6505133_DonorA_FFPE-probes_tissue_positions_list.csv.gz
│  └─ ...
├─ processed/
│  ├─ processed_GSM6505133.h5ad
│  └─ ...
└─ outputs/
   ├─ integrated_GSM6505133.h5ad
   ├─ gat_spatial_model.pt
   └─ training_log.csv
```

Files with extensions `.h5`, `.h5ad`, `.pt`, `.pth`, and `.ckpt` are ignored by Git.
