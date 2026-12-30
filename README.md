# NeuroCell AI

An interactive Python workshop on brain single-nucleus transcriptomics. Explore a gene across annotated cell types, compare the number of nuclei with the number of donors, and inspect how the software keeps samples separate.

**Python 3.11–3.12 · AnnData · Streamlit · Plotly**

> **Status: technical starter, v0.1. Not yet an analysis of SEA-AD.**
> No SEA-AD subset or research findings are included. Optional demo data are **synthetic** and must never be used to make scientific claims.

## Research question

How can single-nucleus gene-expression measurements help us describe human brain cell populations and explore molecular patterns associated with Alzheimer-related neuropathology?

This project is an open-source educational workshop and interactive exploratory analysis application. It is **not a clinical or diagnostic tool**. Association does not establish causality.

## Explore the project

| Goal | Start here |
| --- | --- |
| Try the demo without research data | [Synthetic walkthrough](#synthetic-walkthrough) |
| Review the input assumptions | [Data contract](docs/data_contract.md) and [provenance template](data/provenance.template.json) |
| Follow the code | [Explorer](app/streamlit_app.py) → [validation](src/neurocell_ai/data.py) → [summaries](src/neurocell_ai/analysis.py) |
| Check the implementation | [Core tests](tests/test_science.py) and [regression tests](tests/test_regressions.py) |
| Teach the workshop | [Instructor guide](docs/workshop_guide.md) and [notebook](notebooks/01_neurocell_ai_workshop.ipynb) |

## Scientific context and sources

- [SEA-AD official data and download policy](https://brain-map.org/consortia/sea-ad/our-data)
- [Allen ABC Atlas data access](https://alleninstitute.github.io/abc_atlas_access/)
- [SEA-AD 2026 multiregion release](https://alleninstitute.github.io/abc_atlas_access/descriptions/SEA-AD-Multiregion-10X.html)
- [SEA-AD team's reproducible pipelines](https://github.com/AllenInstitute/SEA-AD_Multiregion_2026)

**Source distinction:** open processed datasets are not the same as controlled-access raw sequencing reads. Check each dataset's version and terms before downloading or redistributing a subset. Cite the primary publication **and** the exact dataset release.

## Quick start on macOS or Linux

Run from the repository root with micromamba initialized in your shell.

```bash
micromamba create -n neurocell-ai python=3.11 -c conda-forge -y
micromamba activate neurocell-ai
python -m pip install -e '.[dev,app,analysis]'
pytest -q
```

With an approved, prepared real SEA-AD workshop file at `data/seaad_workshop_subset.h5ad`:

```bash
streamlit run app/streamlit_app.py
```

### Synthetic walkthrough

```bash
python scripts/make_synthetic_fixture.py --output data/SYNTHETIC_demo.h5ad
streamlit run app/streamlit_app.py
```

Choose **SYNTHETIC** in the dataset selector. Check for the warning before exploring the plots. The [generator](scripts/make_synthetic_fixture.py) defines 120 simulated nuclei, 12 genes and 4 simulated donors. These are fixture dimensions, not study findings.

For a useful software check, inspect the composition table. Each of the six simulated cell types should have 20 nuclei from four donors. Changing the gene selector should update the expression plot without changing those totals. Demo output must never be reported as a research result.

## Reproducible data preparation

1. Select a single authorized source dataset and record its version, permanent link, terms, and citation.
2. Download a *manageable* region file on a properly provisioned machine (not during a live workshop).
3. Inspect actual `adata.obs.columns`, `adata.layers.keys()`, and `adata.X` scale before doing any transformation.
4. Generate a donor-aware subset using the configurable script:

```bash
python scripts/prepare_subset.py \
  --input /path/to/official_download.h5ad \
  --output data/seaad_workshop_subset.h5ad \
  --donor-col YOUR_VERIFIED_DONOR_COLUMN \
  --cell-type-col YOUR_VERIFIED_CELL_TYPE_COLUMN \
  --sample-col YOUR_VERIFIED_SAMPLE_COLUMN \
  --per-group 30 \
  --seed 42
```

5. Inspect and complete `data/provenance.json` using `data/provenance.template.json`. The script does not infer whether `X` contains *raw counts*; it preserves original matrices and their semantics.
6. Validate the exercise in a clean Colab before distributing. Preserve enough biological replicates for any donor-level question, or keep results descriptive only.

## Structure

- `src/neurocell_ai/`: dataset validation, expression summaries, donor-level pseudobulk.
- `app/`: interactive Streamlit data explorer and research-integrity checks.
- `notebooks/`: participants' Colab workshop.
- `scripts/`: source-aware subset preparation; explicitly synthetic software fixture.
- `tests/`: lightweight unit tests; no need to download patient data.
- `docs/`: workshop, scientific guardrails, and data contract.

## Important scientific guardrails

- Cell type marker genes are informative but not exclusive.
- UMAP is an embedding of transcriptomic similarity, **not** a physical brain map.
- Counts from cells in the same donor are not independent biological replicates.
- Differential expression across people requires an appropriate donor/sample design, adjustment of covariates, and model validation. This starter creates pseudobulk **counts only**; it does **not** silently perform disease hypothesis testing.
- AI output must be treated as a hypothesis or draft to verify, with source evidence and uncertainty.
- No real individual-level health information or restricted identifiers should be pasted into third-party AI tools.

## Ownership and licensing

Starter code: MIT license (see `LICENSE`). **This does not confer rights to redistribute SEA-AD data.** External data follow their own terms and citation policies.
