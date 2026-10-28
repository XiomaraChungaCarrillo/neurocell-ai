# NeuroCell AI · 150-minute workshop plan

**Audience:** mixed undergraduate students, third to final year, health sciences and engineering. Teach all essential concepts without presuming prior Python knowledge.

**Learning outcomes:** describe an AnnData matrix; distinguish cells/genes/donors; interpret QC, UMAP and marker-gene expression; assess a donor-level inference trap; use AI for auditable hypotheses.

| Time | Module | Concrete participant action |
|---|---|---|
| 00–15 | A real neuroscience question | Hypothesis and limits of observational research |
| 15–35 | Anatomy of snRNA-seq | Read `obs`, `var`, `X`, metadata |
| 35–55 | Data integrity | Inspect dimensions, counts vs normalized data, QC |
| 55–85 | Cell populations | UMAP and marker expression |
| 85–110 | Scientific challenge | Each group picks 1 marker and writes one *descriptive* result |
| 110–130 | Claude as scientific copilot | Ask for alternative explanations, confounders and verification |
| 130–145 | Explorer demo | Show app and provenance guardrails |
| 145–150 | Closing | QR, quiz, future experimental validation |

**Two challenge levels:** beginners inspect and describe one visualization; advanced participants propose a donor-level model and identify covariates. Neither group should infer Alzheimer causality from a marker plot.

**Data distribution:** prepare source subset in advance, host only after verifying terms, run Colab test with new accounts, bring a laptop and offline screenshots as fallback.

**AI exercise:** "A plot shows higher median TREM2 expression for one annotated group. List 3 competing hypotheses, 3 data-quality checks, and 2 experiments to test causality; do not claim diagnosis or causation. State sources and uncertainty."

**Scientific reveal:** thousands of nuclei are not thousands of independent patients. Identify experimental unit and show aggregated donor counts before drawing group conclusions.
