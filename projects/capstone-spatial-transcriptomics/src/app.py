"""Streamlit viewer for capstone spatial transcriptomics outputs."""

from __future__ import annotations

import base64
import json
import os
import tempfile
from io import BytesIO

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import requests
import scanpy as sc
import streamlit as st
from PIL import Image
from scipy.spatial import cKDTree


MARKERS = {
    "Tumor_Classical": ["KRT19", "KRT8", "EPCAM", "CEACAM5", "CEACAM6"],
    "Tumor_Aggressive": ["S100A6", "LGALS4", "MUC1", "CTSE", "AGR2"],
    "Tumor_Invasive": ["ITGB4", "LAMB3", "ITGB6", "ENO1"],
    "Exocrine_Normal": ["AMY2A", "CPA1", "PRSS1", "CTRC", "CELA3A"],
    "TAN_Stressed_Exocrine": ["REG3A", "REG1A", "SPINK1", "MUC5AC", "STAT3"],
    "Endocrine_Islets": ["INS", "GCG", "SST", "PPY"],
    "Stroma_Matrix": ["COL1A1", "COL1A2", "COL3A1", "FN1"],
    "Stroma_Remodeling": ["DCN", "SPARC", "THBS1", "MMP11", "VCAN"],
    "Macrophage_General": ["CD74", "CSF1R", "C1QA"],
    "Macrophage_Suppressive": ["CD163", "MSR1"],
    "TME_Signaling": ["CXCR4", "CXCL12"],
}


st.set_page_config(page_title="Law of Biology: Spatial Transcriptomics Viewer", layout="wide")
st.title("Law of Biology: Spatial Transcriptomics Viewer")


def choose_representation(adata: sc.AnnData) -> str:
    if "X_gat" in adata.obsm:
        return "X_gat"
    if "X_pca" not in adata.obsm:
        sc.tl.pca(adata, svd_solver="arpack")
    return "X_pca"


def auto_name_clusters(adata: sc.AnnData, cluster_key: str = "spatial_domain") -> sc.AnnData:
    if "rank_genes_groups" not in adata.uns:
        sc.tl.rank_genes_groups(adata, cluster_key, method="wilcoxon")

    new_categories = []
    for cluster in adata.obs[cluster_key].cat.categories:
        cluster_id = str(cluster)
        top_genes = adata.uns["rank_genes_groups"]["names"][cluster_id][:300]
        top_genes_safe = [str(gene).strip().upper() for gene in top_genes]
        scores = {domain: 0 for domain in MARKERS}

        for domain, markers in MARKERS.items():
            for marker in markers:
                if marker in top_genes_safe:
                    scores[domain] += 300 - top_genes_safe.index(marker)

        best_match = max(scores, key=scores.get)
        suffix = best_match if scores[best_match] > 0 else "Unknown"
        new_categories.append(f"{cluster} ({suffix})")

    adata.obs[cluster_key] = adata.obs[cluster_key].cat.rename_categories(new_categories)
    return adata


def apply_spatial_tan_filtering(
    adata: sc.AnnData,
    cluster_key: str = "spatial_domain",
    distance_threshold: float = 150.0,
) -> sc.AnnData:
    if "spatial" not in adata.obsm:
        return adata

    labels = adata.obs[cluster_key].astype(str).values
    coords = adata.obsm["spatial"]
    tumor_idx = np.where(["Tumor" in label for label in labels])[0]
    exocrine_idx = np.where(["Exocrine" in label for label in labels])[0]

    if len(tumor_idx) == 0 or len(exocrine_idx) == 0:
        return adata

    tree = cKDTree(coords[tumor_idx])
    distances, _ = tree.query(coords[exocrine_idx])
    tan_indices = exocrine_idx[distances < distance_threshold]

    if len(tan_indices) > 0:
        new_labels = adata.obs[cluster_key].astype(str).copy()
        new_labels.iloc[tan_indices] = "TAN (Spatial Border)"
        adata.obs[cluster_key] = new_labels.astype("category")

    return adata


@st.cache_data(show_spinner=False)
def fetch_gene_info(gene_symbol: str) -> tuple[str, str]:
    try:
        url = f"https://mygene.info/v3/query?q=symbol:{gene_symbol}&species=human&fields=name,go,summary"
        response = requests.get(url, timeout=3).json()
        hits = response.get("hits", [])
        if not hits:
            return "No function info", "Unknown"

        hit = hits[0]
        function = hit.get("name", "No function info")
        go_bp = hit.get("go", {}).get("BP") if isinstance(hit.get("go"), dict) else None
        if isinstance(go_bp, list):
            function = " / ".join(item.get("term", "") for item in go_bp[:2])
        elif isinstance(go_bp, dict):
            function = go_bp.get("term", function)

        summary = hit.get("summary", "").lower()
        if "oncogene" in summary or "proto-oncogene" in summary:
            role = "Oncogene"
        elif "tumor suppressor" in summary:
            role = "Tumor suppressor"
        elif "kinase" in summary:
            role = "Kinase"
        elif "transcription factor" in summary:
            role = "Transcription factor"
        elif "receptor" in summary:
            role = "Receptor"
        elif "cytokine" in summary or "chemokine" in summary:
            role = "Cytokine/Chemokine"
        elif "collagen" in summary or "matrix" in summary:
            role = "Structural/Matrix"
        else:
            role = "General/Other"
        return function, role
    except requests.RequestException:
        return "Lookup failed", "Error"


@st.cache_resource(show_spinner=False)
def load_and_cluster(h5ad_path: str, resolution: float, tan_threshold: float) -> sc.AnnData:
    adata = sc.read_h5ad(h5ad_path)
    rep_key = choose_representation(adata)
    sc.pp.neighbors(adata, use_rep=rep_key)
    sc.tl.leiden(adata, resolution=resolution, key_added="spatial_domain")
    sc.tl.rank_genes_groups(adata, "spatial_domain", method="wilcoxon")
    adata = auto_name_clusters(adata)
    adata = apply_spatial_tan_filtering(adata, distance_threshold=tan_threshold)
    return adata


def image_to_data_url(img: np.ndarray) -> str:
    pil_img = Image.fromarray(img)
    buffer = BytesIO()
    pil_img.save(buffer, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buffer.getvalue()).decode()


def plot_spatial(adata: sc.AnnData, color_col: str, img: np.ndarray | None = None, scalefactor: float = 1.0) -> go.Figure:
    coords = adata.obsm["spatial"] * scalefactor if "spatial" in adata.obsm else adata.obsm["X_umap"]
    labels = adata.obs[color_col].astype(str)

    fig = go.Figure()
    for label in np.unique(labels):
        idx = labels == label
        fig.add_trace(
            go.Scattergl(
                x=coords[idx, 0],
                y=coords[idx, 1],
                mode="markers",
                marker=dict(size=6, opacity=0.75),
                name=str(label),
                text=adata.obs_names[idx],
                hoverinfo="text+name",
            )
        )

    layout = dict(
        title="Spatial Domain Plot",
        plot_bgcolor="white",
        width=850,
        height=650,
        xaxis_visible=False,
        yaxis_visible=False,
        yaxis=dict(autorange="reversed"),
    )

    if img is not None:
        fig.add_layout_image(
            dict(
                source=image_to_data_url(img),
                xref="x",
                yref="y",
                x=0,
                y=0,
                sizex=img.shape[1],
                sizey=img.shape[0],
                sizing="stretch",
                opacity=1,
                layer="below",
            )
        )
        layout["xaxis"] = dict(visible=False, range=[0, img.shape[1]])
        layout["yaxis"] = dict(visible=False, range=[img.shape[0], 0])

    fig.update_layout(**layout)
    return fig


st.sidebar.header("Data")
uploaded_h5ad = st.sidebar.file_uploader("Integrated AnnData (.h5ad)", type=["h5ad"])
uploaded_img = st.sidebar.file_uploader("Optional histology image", type=["png", "jpg", "jpeg"])
uploaded_json = st.sidebar.file_uploader("Optional scale-factor JSON", type=["json"])

st.sidebar.header("Settings")
resolution = st.sidebar.slider("Leiden resolution", min_value=0.1, max_value=2.0, value=1.0, step=0.1)
tan_threshold = st.sidebar.slider("TAN distance threshold", min_value=0.0, max_value=500.0, value=150.0, step=10.0)

if uploaded_h5ad:
    with tempfile.NamedTemporaryFile(delete=False, suffix=".h5ad") as tmp_h5ad:
        tmp_h5ad.write(uploaded_h5ad.read())
        h5ad_temp = tmp_h5ad.name

    try:
        with st.spinner("Clustering and annotating spatial domains..."):
            adata = load_and_cluster(h5ad_temp, resolution=resolution, tan_threshold=tan_threshold)
    finally:
        os.remove(h5ad_temp)

    image = None
    scalefactor = 1.0
    if uploaded_img:
        image = np.array(Image.open(uploaded_img))
    if uploaded_json:
        scalefactors = json.load(uploaded_json)
        scalefactor = scalefactors.get("tissue_hires_scalef", 1.0)

    col1, col2 = st.columns([5, 5])
    with col1:
        st.subheader("Spatial domains")
        st.plotly_chart(plot_spatial(adata, "spatial_domain", image, scalefactor), use_container_width=True)

    with col2:
        st.subheader("Marker genes")
        clusters = adata.obs["spatial_domain"].cat.categories.tolist()
        selected_cluster = st.selectbox("Domain", clusters)
        cluster_index = clusters.index(selected_cluster)
        top_genes = adata.uns["rank_genes_groups"]["names"][str(cluster_index)][:15]

        rows = []
        for gene in top_genes:
            function, role = fetch_gene_info(str(gene))
            rows.append({"Gene": gene, "Role": role, "Function": function})
        st.dataframe(pd.DataFrame(rows), use_container_width=True)
else:
    st.info("Upload an integrated .h5ad file to start.")
