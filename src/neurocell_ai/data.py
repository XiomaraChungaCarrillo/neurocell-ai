"""Validate workshop AnnData files without assuming data are raw counts."""
from pathlib import Path

REQUIRED_OBS = ("donor_id", "sample_id", "cell_type")


def validate_adata(adata, *, require_counts=False):
    """Validate scientific metadata required for teaching and donor grouping."""
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError("AnnData must have at least one nucleus and gene")
    missing = sorted(set(REQUIRED_OBS) - set(adata.obs.columns))
    if missing:
        raise ValueError(f"Missing essential observation metadata: {missing}")
    for col in REQUIRED_OBS:
        if adata.obs[col].isna().any() or adata.obs[col].astype(str).str.strip().eq("").any():
            raise ValueError(f"Missing or empty values in {col}")
    if not adata.var_names.is_unique or not adata.obs_names.is_unique:
        raise ValueError("Duplicated gene or nucleus identifiers")
    if require_counts and "counts" not in adata.layers:
        raise ValueError("No documented 'counts' layer. Pseudobulk requires original raw counts")
    return adata


def read_workshop_data(filename, *, require_counts=False):
    from anndata import read_h5ad
    path = Path(filename)
    if not path.is_file():
        raise FileNotFoundError(f"No dataset at {path}. See README: prepare the REAL subset first.")
    data = read_h5ad(path)
    if path.name == "seaad_workshop_subset.h5ad" and data.uns.get("synthetic_fixture", False):
        raise ValueError("A synthetic fixture cannot be presented as real SEA-AD data")
    return validate_adata(data, require_counts=require_counts)
