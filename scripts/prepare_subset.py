"""Create a nucleus subset from a verified, locally downloaded SEA-AD h5ad.

Requires substantial RAM for metadata and source I/O; run BEFORE the workshop.
No scientific inference or assumptions about expression normalization.
"""
import argparse
from pathlib import Path
import json
import numpy as np
from anndata import read_h5ad


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--donor-col", required=True)
    parser.add_argument("--sample-col", required=True)
    parser.add_argument("--cell-type-col", required=True)
    parser.add_argument("--per-group", type=int, default=30)
    parser.add_argument("--max-cells", type=int, default=6000)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()
    if args.per_group < 1 or args.max_cells < 1:
        parser.error("per-group and max-cells must be >= 1")
    if not args.input.exists():
        parser.error("Source file absent. Download through official access resources first.")
    source = read_h5ad(args.input, backed="r")
    try:
        for field in [args.donor_col, args.sample_col, args.cell_type_col]:
            if field not in source.obs.columns:
                parser.error(f"Required source metadata {field!r} missing; inspect the release metadata")
        obs = source.obs[[args.donor_col, args.sample_col, args.cell_type_col]]
        if obs.isna().any().any():
            parser.error("Missing metadata values; curate the source first")
        rng = np.random.default_rng(args.seed)
        picks = []
        # Donor-aware stratification with a hard overall cap; no guaranteed representativeness.
        for _, ix in obs.groupby([args.donor_col, args.sample_col, args.cell_type_col], observed=True).indices.items():
            picks.extend(rng.choice(ix, size=min(len(ix), args.per_group), replace=False).tolist())
        if len(picks) > args.max_cells:
            picks = rng.choice(np.asarray(picks), size=args.max_cells, replace=False).tolist()
        picks = np.sort(np.asarray(picks, dtype=int))
        if len(picks) == 0:
            parser.error("No valid nuclei selected")
        subset = source[picks, :].to_memory()
        subset.obs["donor_id"] = subset.obs[args.donor_col].astype(str)
        subset.obs["sample_id"] = subset.obs[args.sample_col].astype(str)
        subset.obs["cell_type"] = subset.obs[args.cell_type_col].astype(str)
        subset.uns["neurocell_sampling"] = json.dumps({"strategy": "stratified_by_donor_sample_cell_type", "seed": args.seed, "per_group": args.per_group, "max_cells": args.max_cells, "source_file": str(args.input), "source_obs_columns": [args.donor_col, args.sample_col, args.cell_type_col], "warning": "May distort cell type frequencies; exploratory teaching subset only."})
        args.output.parent.mkdir(parents=True, exist_ok=True)
        subset.write_h5ad(args.output, compression="gzip")
        print(f"Wrote {len(picks)} nuclei × {subset.n_vars} genes to {args.output}")
        print("MANUAL: document the original URL, dataset version, license/terms, matrix scaling and checksum in data/provenance.json")
    finally:
        source.file.close()

if __name__ == "__main__":
    main()
