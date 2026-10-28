"""Engineering-only synthetic fixture. NEVER report as brain data."""
import argparse
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=Path("data/SYNTHETIC_demo.h5ad"))
    args = parser.parse_args()
    rng = np.random.default_rng(42)
    genes = ["SLC17A7", "GAD1", "GAD2", "AQP4", "GFAP", "P2RY12", "TMEM119", "PLP1", "MBP", "CLDN5", "APOE", "TREM2"]
    types = ["excitatory", "inhibitory", "astrocyte", "microglia", "oligodendrocyte", "endothelial"]
    celltypes = np.repeat(types, 20)
    donors = np.tile(np.repeat(["SIM_DONOR_01", "SIM_DONOR_02", "SIM_DONOR_03", "SIM_DONOR_04"], 5), len(types))
    counts = rng.poisson(lam=1.5, size=(len(celltypes), len(genes))).astype(np.int32)
    adata = ad.AnnData(X=counts.astype(float), obs=pd.DataFrame({"cell_type":celltypes, "donor_id":donors, "sample_id":donors}, index=[f"SIM_NUCLEUS_{i:04d}" for i in range(len(celltypes))]), var=pd.DataFrame(index=genes))
    adata.layers["counts"] = counts
    import scanpy as sc
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.tl.pca(adata, n_comps=5)
    sc.pp.neighbors(adata, n_neighbors=10, n_pcs=5)
    sc.tl.umap(adata, random_state=42)
    adata.uns["synthetic_fixture"] = True
    args.output.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.output)
    print(f"Wrote SYNTHETIC example (NOT scientific): {args.output}")

if __name__ == "__main__":
    main()
