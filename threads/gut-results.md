# Gut microbiome results

Reviewed: 2026-12-17

**Scientific stage:** Publication

**Implementation stage:** Structured

**Work status:** Parked

**Assessment basis (codex):** Step 5.1 assembles defined comparisons and main figures rather than only testing a new question. Processing and plotting are separated into reusable modules. December changes to the notebook and helpers suggest Active. Saved NameErrors mean a clean full run is not established; they are historical outputs, not failures reproduced in this review. Selection for the paper is not confirmed, so Publication is not assigned yet.

**Evidence snapshot:** Analysis and figures present; conclusions unconfirmed

**Question:** How do predicted interactions and abundances compare with experimental evidence?

**Current evidence:** Step 5.1 contains steady-state exchange figures, metabolomics comparisons, gLV comparisons, abundance analysis and overlap statistics. Figure files are present. Their final interpretation and freshness are not confirmed by this review.

**Key files:**

- [notebooks/Step 5.1. Results - SteadierCom - gut microbiome.ipynb](../notebooks/Step%205.1.%20Results%20-%20SteadierCom%20-%20gut%20microbiome.ipynb)
- [functions/analysis/compare_metabolomics/processing.py](../functions/analysis/compare_metabolomics/processing.py)
- [functions/analysis/compare_glv/processing.py](../functions/analysis/compare_glv/processing.py)
- [figures/gut_metabolomics.png](../figures/gut_metabolomics.png)
- [figures/gut_steadiercom_abundance.png](../figures/gut_steadiercom_abundance.png)

**Depends on:** Venturelli experimental data, selected simulation runs, metabolite mappings/classes and analysis thresholds.

**If something changes:** Changed runs, mappings, classes or scoring thresholds → revisit the corresponding comparisons and figures.

[Back to thread index](../THREADS.md)


## Logging and keeping track
**Suggested resume point:** 
- adjust main figures to the direction from supervisors
- move code for creating some of the figures into reusable modules


