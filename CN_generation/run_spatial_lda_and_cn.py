# =========================================================
# CN generation workflow
# =========================================================

import os
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import scimap as sm
from scipy import sparse


# =========================================================
# 1. Define paths
# =========================================================
project_dir = Path(
    os.environ.get("CANVAS_PROJECT_DIR", "/path/to/CANVAS_project")
)

work_dir = project_dir / "cn_generation"
raw_dir = work_dir / "rawdata"
out_dir = work_dir / "results"

out_dir.mkdir(parents=True, exist_ok=True)

metadata_file = raw_dir / "metadata_for_scimap.csv"

h5ad_input_file = out_dir / "metadata_for_scimap.h5ad"
h5ad_output_file = out_dir / "spatial_lda_cn_k10.h5ad"

out_file = out_dir / "CN_annotation_k10.csv"
log_file = out_dir / "cn_generation_k10.log"


# =========================================================
# 2. Parameters
# =========================================================
# Neighborhood radius used to construct local spatial neighborhoods.
# This value should be adjusted for each dataset based on the data resolution.
radius = 80

spatial_lda_label = "spatial_lda"
cn_label = "CN_k10"

k = 10
random_seed = 1

np.random.seed(random_seed)


# =========================================================
# 3. Configure logging
# =========================================================

logging.basicConfig(
    filename=log_file,
    level=logging.INFO,
    format="%(asctime)s:%(levelname)s:%(message)s"
)

logging.info("CN generation started.")


# =========================================================
# 4. Load metadata
# =========================================================

if not metadata_file.exists():
    raise FileNotFoundError(f"Metadata file not found: {metadata_file}")

meta = pd.read_csv(metadata_file)

required_cols = [
    "CellID",
    "imageid",
    "phenotype",
    "X_centroid",
    "Y_centroid"
]

missing_cols = [x for x in required_cols if x not in meta.columns]
if len(missing_cols) > 0:
    raise ValueError(f"Missing required columns: {missing_cols}")

meta = meta.dropna(subset=required_cols).copy()

meta["CellID"] = meta["CellID"].astype(str)
meta["imageid"] = meta["imageid"].astype(str)
meta["phenotype"] = meta["phenotype"].astype(str)

meta["X_centroid"] = pd.to_numeric(meta["X_centroid"], errors="coerce")
meta["Y_centroid"] = pd.to_numeric(meta["Y_centroid"], errors="coerce")

meta = meta.dropna(subset=["X_centroid", "Y_centroid"]).copy()

# Ensure unique cell IDs.
if not meta["CellID"].is_unique:
    logging.warning("CellID is not unique. Re-generating unique CellID values.")
    meta["CellID"] = ["Cell_" + str(i + 1) for i in range(meta.shape[0])]

meta.index = meta["CellID"].values

logging.info(f"Loaded metadata: {meta.shape}")
logging.info(f"Number of images/units: {meta['imageid'].nunique()}")
logging.info(f"Number of phenotypes: {meta['phenotype'].nunique()}")


# =========================================================
# 5. Create AnnData object
# =========================================================

# scimap uses adata.obs for this workflow.
# A minimal sparse matrix is used as placeholder X.
X = sparse.csr_matrix((meta.shape[0], 1), dtype=np.float32)

adata = ad.AnnData(
    X=X,
    obs=meta.copy(),
    var=pd.DataFrame(index=["placeholder"])
)

adata.write_h5ad(h5ad_input_file)

logging.info(f"Saved initial AnnData object to: {h5ad_input_file}")


# =========================================================
# 6. Run spatial-LDA
# =========================================================

logging.info("Running spatial-LDA.")

try:
    adata = sm.tl.spatial_lda(
        adata,
        phenotype="phenotype",
        x_coordinate="X_centroid",
        y_coordinate="Y_centroid",
        imageid="imageid",
        method="radius",
        radius=radius,
        label=spatial_lda_label
    )
except TypeError:
    logging.info("Running spatial-LDA with default scimap column names.")
    adata = sm.tl.spatial_lda(
        adata,
        method="radius",
        radius=radius,
        label=spatial_lda_label
    )

logging.info("Finished spatial-LDA.")


# =========================================================
# 7. Run K-means clustering with K=10
# =========================================================

logging.info("Running K-means clustering with K=10.")

adata = sm.tl.spatial_cluster(
    adata,
    df_name=spatial_lda_label,
    method="kmeans",
    k=k,
    label=cn_label,
    verbose=False
)

logging.info("Finished K-means clustering.")


# =========================================================
# 8. Standardize CN labels
# =========================================================

raw_cluster = adata.obs[cn_label].astype(str)

unique_clusters = sorted(
    raw_cluster.unique(),
    key=lambda x: int(float(x)) if x.replace(".", "", 1).isdigit() else x
)

cluster_map = {
    old: f"CN{idx + 1:02d}"
    for idx, old in enumerate(unique_clusters)
}

adata.obs["CN_label"] = raw_cluster.map(cluster_map).astype("category")

logging.info(f"Cluster mapping: {cluster_map}")


# =========================================================
# 9. Export results
# =========================================================

export_cols = [
    "CellID",
    "imageid",
    "phenotype",
    "X_centroid",
    "Y_centroid",
    "CN_label",
    cn_label
]

optional_cols = [
    "source"
]

export_cols = export_cols + [
    x for x in optional_cols if x in adata.obs.columns
]

adata.obs[export_cols].to_csv(out_file, index=True)
adata.write_h5ad(h5ad_output_file)

logging.info(f"Saved CN annotation table to: {out_file}")
logging.info(f"Saved AnnData object to: {h5ad_output_file}")
logging.info("CN generation completed successfully.")
