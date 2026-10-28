# Scientific data contract (v0.1)

Input: one local, **already curated** AnnData `.h5ad` for a teaching subset.

## Required `adata.obs` fields

- `donor_id`: stable coded donor identity; no names or direct identifiers.
- `sample_id`: tissue sample or library identity; must correspond to actual dataset metadata.
- `cell_type`: published source label, or separately documented author annotation.

Identifiers and `adata.var_names` must be unique, nonempty and validated.

## Expression layers

- `adata.X`: processed expression when documented by the source. **Do not assume normalization or log transform.**
- `adata.layers['counts']`: optional original nonnegative integer molecule counts **only if proven by source documentation**. Without it, `pseudobulk_counts` refuses to run.
- `adata.obsm['X_umap']`: optional previously computed 2-dimensional embedding. Must disclose whether it is source-provided or recomputed and its analysis parameters.

## Scientific boundaries

A subset stratified by donor and cell type is **not** suitable for estimating natural cell abundances; this would require considering sampling design and donor variation.

The pseudobulk helper sums counts per `(donor_id, sample_id, cell_type)` but **does not** run differential testing. Replication, pathology metadata and batch effects must be evaluated before inference.

Markers: SLC17A7; GAD1/GAD2; AQP4/GFAP; P2RY12/TMEM119; PLP1/MBP; CLDN5. These are contextual reference markers, not exclusive cell identities.
