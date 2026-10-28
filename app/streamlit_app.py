"""Interactive, descriptive explorer: never runs clinical prediction."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

from neurocell_ai.data import read_workshop_data
from neurocell_ai.analysis import cell_type_counts, gene_expression_table

st.set_page_config(page_title="NeuroCell AI Explorer", page_icon="🧠", layout="wide")
st.title("🧠 NeuroCell AI Explorer")
st.caption("Exploratory research education · Not for clinical or diagnostic use")

real = Path("data/seaad_workshop_subset.h5ad")
demo = Path("data/SYNTHETIC_demo.h5ad")
options = {"REAL SEA-AD subset (provenance required)": real, "SYNTHETIC software fixture (not scientific data)": demo}
existing = {k: v for k, v in options.items() if v.is_file()}
if not existing:
    st.warning("No local dataset found. See README for REAL data preparation or SYNTHETIC fixture generation.")
    st.stop()
chosen = st.selectbox("Choose dataset", list(existing))
path = existing[chosen]
is_demo = "SYNTHETIC" in chosen
if is_demo:
    st.error("SYNTHETIC DATA — debug and classroom software testing only. Do NOT use these figures for biological conclusions.")
else:
    prov = Path("data/provenance.json")
    if not prov.exists():
        st.error("Scientific provenance is missing. Create and verify data/provenance.json before reporting results.")
        st.stop()
    record = json.loads(prov.read_text())
    essential = ["dataset_name", "source_url", "source_version", "terms_url", "sampling_strategy"]
    missing = [k for k in essential if not record.get(k)]
    if missing or record.get("matrix_X_semantics") in ("", "UNVERIFIED", None):
        st.error(f"Incomplete provenance: {missing}; verify matrix_X_semantics")
        st.stop()
    st.caption("Source: " + record["dataset_name"] + " · " + record["source_version"])

@st.cache_resource(show_spinner="Loading transcriptome subset...")
def load(file_path, mtime):
    return read_workshop_data(file_path)

try:
    adata = load(str(path), path.stat().st_mtime)
except Exception as err:
    st.error(f"Dataset validation failed: {err}")
    st.stop()

col1, col2, col3 = st.columns(3)
col1.metric("Nuclei", f"{adata.n_obs:,}")
col2.metric("Genes", f"{adata.n_vars:,}")
col3.metric("Donors", f"{adata.obs['donor_id'].nunique():,}")

st.subheader("Cellular composition · descriptive only")
st.dataframe(cell_type_counts(adata), use_container_width=True)

st.subheader("Transcriptomic UMAP")
if "X_umap" in adata.obsm:
    umap = np.asarray(adata.obsm["X_umap"])
    if umap.ndim == 2 and umap.shape == (adata.n_obs, 2):
        frame = pd.DataFrame({"UMAP 1": umap[:,0], "UMAP 2": umap[:,1], "cell_type": adata.obs["cell_type"].astype(str).to_numpy()})
        st.plotly_chart(px.scatter(frame, x="UMAP 1", y="UMAP 2", color="cell_type", render_mode="webgl", title="Gene expression similarity embedding (not physical brain anatomy)"), use_container_width=True)
    else:
        st.warning("X_umap shape is not (n_nuclei, 2).")
else:
    st.info("No X_umap embedding included. To show one, compute UMAP from a properly documented analysis pipeline.")

st.subheader("Explore expression (not proof of pathogenicity)")
priority = [x for x in ["TREM2", "APOE", "GFAP", "AQP4", "GAD1", "SLC17A7", "MBP"] if x in adata.var_names]
genes = priority or list(map(str, adata.var_names[:20]))
gene = st.selectbox("Gene", genes)
if gene:
    table = gene_expression_table(adata, gene, max_nuclei=10000)
    st.plotly_chart(px.box(table, x="cell_type", y="expression", points=False, title=f"{gene} · descriptive expression; inspect matrix normalization"), use_container_width=True)

st.subheader("Research integrity check")
if "counts" in adata.layers:
    st.success("A 'counts' layer exists. Verify its raw-count provenance before pseudobulk aggregation.")
else:
    st.warning("No confirmed raw counts layer: do not conduct pseudobulk differential expression.")
if adata.obs["donor_id"].nunique() < 4:
    st.warning("Very few biological donors: descriptive patterns should not be treated as generalizable differences.")
st.info("Claude can suggest interpretations, but this app never assigns causal or diagnostic significance to genes. Check source papers and donor-level validity.")
