# =========================================================
# Visualization after spatial-LDA CN generation
# =========================================================

import os
from pathlib import Path
import pandas as pd
import scanpy as sc
import scimap as sm
import plotly.express as px
import matplotlib.pyplot as plt


# =========================================================
# 1. Define paths
# =========================================================

project_dir = Path(
    os.environ.get("CANVAS_PROJECT_DIR", "/path/to/CANVAS_project")
)

work_dir = project_dir / "cn_generation"
results_dir = work_dir / "results"
out_dir = results_dir / "visualization"

out_dir.mkdir(parents=True, exist_ok=True)

h5ad_file = results_dir / "spatial_lda_cn_k10.h5ad"

# Output folders
table_dir = out_dir / "tables"
figure_dir = out_dir / "figures"
html_dir = out_dir / "html"

table_dir.mkdir(parents=True, exist_ok=True)
figure_dir.mkdir(parents=True, exist_ok=True)
html_dir.mkdir(parents=True, exist_ok=True)


# =========================================================
# 2. Load AnnData object
# =========================================================

adata = sc.read_h5ad(h5ad_file)

required_cols = [
    "imageid",
    "phenotype",
    "CN_label",
    "X_centroid",
    "Y_centroid"
]

missing_cols = [x for x in required_cols if x not in adata.obs.columns]
if len(missing_cols) > 0:
    raise ValueError(f"Missing required columns in adata.obs: {missing_cols}")

adata.obs["imageid"] = adata.obs["imageid"].astype(str)
adata.obs["phenotype"] = adata.obs["phenotype"].astype(str)
adata.obs["CN_label"] = adata.obs["CN_label"].astype(str)

print(adata)
print(adata.obs[["imageid", "phenotype", "CN_label"]].head())


# =========================================================
# 3. Summary tables
# =========================================================

# Cell counts per CN
cn_count = (
    adata.obs
    .groupby("CN_label")
    .size()
    .reset_index(name="n_cells")
)

cn_count.to_csv(
    table_dir / "CN_cell_counts.csv",
    index=False
)

# CN abundance per image/unit
cn_by_image = (
    adata.obs
    .groupby(["imageid", "CN_label"])
    .size()
    .reset_index(name="n")
)

cn_by_image["fraction"] = (
    cn_by_image
    .groupby("imageid")["n"]
    .transform(lambda x: x / x.sum())
)

cn_by_image.to_csv(
    table_dir / "CN_abundance_by_image.csv",
    index=False
)

# Cell-type composition within each CN
cn_celltype = (
    adata.obs
    .groupby(["CN_label", "phenotype"])
    .size()
    .reset_index(name="n")
)

cn_celltype["fraction"] = (
    cn_celltype
    .groupby("CN_label")["n"]
    .transform(lambda x: x / x.sum())
)

cn_celltype.to_csv(
    table_dir / "CN_celltype_composition.csv",
    index=False
)


# =========================================================
# 4. Helper function for saving matplotlib figures
# =========================================================

def save_current_figure(filename, width=7, height=5):
    fig = plt.gcf()
    fig.set_size_inches(width, height)
    plt.tight_layout()
    fig.savefig(filename, dpi=300, bbox_inches="tight")
    plt.close("all")

# =========================================================
# 5. CN abundance across images/units
# =========================================================

# Plotly stacked barplot by image/unit
cn_by_image_plot = cn_by_image.copy()

fig = px.bar(
    cn_by_image_plot,
    x="imageid",
    y="fraction",
    color="CN_label",
    title="CN abundance across images",
    labels={
        "imageid": "Image / unit",
        "fraction": "CN fraction",
        "CN_label": "CN"
    }
)

fig.update_layout(
    xaxis_tickangle=90,
    width=1000,
    height=500
)

fig.write_html(
    html_dir / "CN_abundance_by_image.html"
)


# =========================================================
# 6. CN-cell type composition heatmap-style table
# =========================================================

cn_celltype_matrix = (
    cn_celltype
    .pivot_table(
        index="CN_label",
        columns="phenotype",
        values="fraction",
        fill_value=0
    )
)

cn_celltype_matrix.to_csv(
    table_dir / "CN_celltype_fraction_matrix.csv"
)




# =========================================================
# 7. Spatial visualization for selected images
# =========================================================
n_images_to_plot = 3
selected_images = list(adata.obs["imageid"].unique())[:n_images_to_plot]

for i, image_id in enumerate(selected_images, start=1):

    adata_one = adata[
        adata.obs["imageid"] == image_id
    ].copy()

    image_tag = f"image_{i:02d}"

    # -----------------------------------------------------
    # 8.1 CN Voronoi map
    # -----------------------------------------------------

    sm.pl.voronoi(
        adata_one,
        color_by="CN_label",
        voronoi_edge_color="black",
        voronoi_line_width=0.2,
        voronoi_alpha=0.8,
        size_max=3000,
        overlay_points=None,
        plot_legend=True,
        legend_size=6
    )

    save_current_figure(
        figure_dir / f"{image_tag}_CN_voronoi.pdf",
        width=6,
        height=6
    )

    # -----------------------------------------------------
    # 8.2 Phenotype Voronoi map
    # -----------------------------------------------------

    sm.pl.voronoi(
        adata_one,
        color_by="phenotype",
        voronoi_edge_color="black",
        voronoi_line_width=0.2,
        voronoi_alpha=0.8,
        size_max=3000,
        overlay_points=None,
        plot_legend=True,
        legend_size=6
    )

    save_current_figure(
        figure_dir / f"{image_tag}_phenotype_voronoi.pdf",
        width=6,
        height=6
    )


# =========================================================
# 8. Lightweight Plotly spatial scatter
# =========================================================

def plot_spatial_scatter(
    adata,
    color_by="CN_label",
    image_id=None,
    x="X_centroid",
    y="Y_centroid",
    size=2,
    out_html=None
):
    tmp = adata.copy()

    if image_id is not None:
        tmp = tmp[tmp.obs["imageid"] == image_id].copy()

    data = pd.DataFrame({
        "x": tmp.obs[x].astype(float).values,
        "y": tmp.obs[y].astype(float).values,
        "label": tmp.obs[color_by].astype(str).values
    })

    data = data.sort_values("label")

    fig = px.scatter(
        data,
        x="x",
        y="y",
        color="label",
        width=900,
        height=800
    )

    fig.update_traces(
        marker=dict(size=size),
        selector=dict(mode="markers")
    )

    fig.update_yaxes(
        autorange="reversed",
        tickformat="g"
    )

    fig.update_xaxes(
        tickformat="g"
    )

    fig.update_layout(
        plot_bgcolor="rgba(0,0,0,0)",
        paper_bgcolor="rgba(0,0,0,0)",
        legend_title_text=color_by
    )

    if out_html is not None:
        fig.write_html(out_html)

    return fig


for i, image_id in enumerate(selected_images, start=1):

    image_tag = f"image_{i:02d}"

    plot_spatial_scatter(
        adata,
        color_by="CN_label",
        image_id=image_id,
        size=3,
        out_html=html_dir / f"{image_tag}_CN_spatial_scatter.html"
    )

    plot_spatial_scatter(
        adata,
        color_by="phenotype",
        image_id=image_id,
        size=3,
        out_html=html_dir / f"{image_tag}_phenotype_spatial_scatter.html"
    )
    
    
print("Visualization completed.")
print(f"Tables saved to: {table_dir}")
print(f"Figures saved to: {figure_dir}")
print(f"Interactive HTML files saved to: {html_dir}")