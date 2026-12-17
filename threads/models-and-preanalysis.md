# Models, medium and auxotrophies

Reviewed: 2026-12-17

**Scientific stage:** Publication

**Implementation stage:** Structured

**Work status:** Parked

**Assessment basis (provisional):** Model choices are implemented in preparation functions and feed the main analyses, while special cases still need reconciliation. Reusable preparation/simulation modules support Structured. December edits to Steps 1–2 suggest Active; the older Step x exploration may itself be parked.

**Evidence snapshot:** Workflow present; decisions need review

**Question:** How should the models and media represent the two experimental communities?

**Current evidence:** Preparation scripts and Steps 1–2 exist. Step x documents panZ naming, additional cysW-related deletions, and biotin/pantothenate transport investigations. Minimal-medium and auxotrophy tables exist for both studies; their freshness has not been established.

**Key files:**

- [notebooks/Step 1.1. Prepare data for analysis - Get models for case studies.ipynb](../notebooks/Step%201.1.%20Prepare%20data%20for%20analysis%20-%20Get%20models%20for%20case%20studies.ipynb)
- [notebooks/Step 2.1. Pre-analysis - auxotrophies and minimal medium.ipynb](../notebooks/Step%202.1.%20Pre-analysis%20-%20auxotrophies%20and%20minimal%20medium.ipynb)
- [notebooks/Step x. investigating behavior of E. coli model.ipynb](../notebooks/Step%20x.%20investigating%20behavior%20of%20E.%20coli%20model.ipynb)
- [scripts_python/Guillen2021/prepare_models_guillen2021.py](../scripts_python/Guillen2021/prepare_models_guillen2021.py)
- [scripts_python/Venturelli2018/prepare_models_venturelli2018.py](../scripts_python/Venturelli2018/prepare_models_venturelli2018.py)

**Depends on:** Source models, experimental data, medium definitions, and accepted model modifications.

**Suggested resume point:** Review which Step x modifications are incorporated in the preparation scripts and identify the intended model directory for each analysis.

**If something changes:** Model/medium changes → review pre-analysis, convergence, simulations and dependent figures.

[Back to thread index](../THREADS.md)
