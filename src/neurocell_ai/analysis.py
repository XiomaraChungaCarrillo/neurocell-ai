"""Descriptive summaries and count-preserving donor-level aggregation."""
import numpy as np
import pandas as pd
from scipy import sparse

from .data import validate_adata


def cell_type_counts(adata):
    """Descriptive number of nuclei and unique donors per annotated cell type."""
    validate_adata(adata)
    frame = adata.obs[["cell_type", "donor_id"]].copy()
    return (frame.groupby("cell_type", observed=True)
            .agg(n_nuclei=("donor_id", "size"), n_donors=("donor_id", "nunique"))
            .reset_index().sort_values("n_nuclei", ascending=False).reset_index(drop=True))


def gene_expression_table(adata, gene, *, max_nuclei=50000, seed=42):
    """Return expression vectors for one gene (descriptive; no statistical test)."""
    validate_adata(adata)
    if gene not in adata.var_names:
        raise KeyError(f"Gene {gene!r} is not in this dataset; check gene symbols/IDs")
    if max_nuclei < 1:
        raise ValueError("max_nuclei must be >= 1")
    n = adata.n_obs
    sampled = (np.sort(np.random.default_rng(seed).choice(n, max_nuclei, replace=False))
               if n > max_nuclei else np.arange(n))
    idx = adata.var_names.get_loc(gene)
    x = adata.X[sampled, idx]
    expression = np.asarray(x.toarray() if sparse.issparse(x) else x).ravel()
    obs = adata.obs.iloc[sampled][["donor_id", "sample_id", "cell_type"]].copy()
    obs["expression"] = expression
    return obs.reset_index(drop=True)


def pseudobulk_counts(adata):
    """Sum original integer counts per (donor, sample, cell type).

    This function is *aggregation only*, not differential expression or inference.
    The caller must prove that `layers['counts']` contains genuine raw counts.
    """
    validate_adata(adata, require_counts=True)
    raw = adata.layers["counts"]
    values = raw.data if sparse.issparse(raw) else np.asarray(raw)
    if not np.all(np.isfinite(values)) or np.any(values < 0) or not np.allclose(values, np.rint(values)):
        raise ValueError("Raw count matrix must be nonnegative, finite integer counts")
    metadata = adata.obs[["donor_id", "sample_id", "cell_type"]]
    groups = metadata.groupby(["donor_id", "sample_id", "cell_type"], sort=True, observed=True).indices
    records = []
    for key, ix in groups.items():
        summed = np.asarray(raw[ix, :].sum(axis=0)).ravel()
        rec = dict(zip(("donor_id", "sample_id", "cell_type"), key))
        rec["n_nuclei"] = len(ix)
        rec.update(zip(adata.var_names, summed))
        records.append(rec)
    return pd.DataFrame.from_records(records)
