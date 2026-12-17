# E. coli main results

Updated: 2026-12-17

**Scientific stage:** Consolidating

**Implementation stage:** Prototype

**Work status:** Parked

**Assessment basis:** The notebook contains main figures and leaves the experimental comparison for interaction-frequency predictions open. The recorded stages are Consolidating/Prototype and work status is Parked. Shared data, processing and plotting functions exist, but their presence alone does not establish the maturity of the complete notebook workflow. The unresolved validation question remains relevant to interpretation.

**Evidence snapshot:** Analysis and figures present; validation question open

**Question:** What do the selected E. coli mutant simulations explain about interactions and abundance?

**Current evidence:** Step 5.2 contains steady-state exchange, interaction-frequency/triplet and abundance analyses. Its markdown explicitly questions how to compare frequency predictions with experimental results. Current figures exist; a settled validation approach was not established.

**Key files:**

- [notebooks/Step 5.2. Results - SteadierCom - E. coli mutants.ipynb](../notebooks/Step%205.2.%20Results%20-%20SteadierCom%20-%20E.%20coli%20mutants.ipynb)
- [functions/data/guillen2021.py](../functions/data/guillen2021.py)
- [functions/analysis/compare_auxotrophies/processing.py](../functions/analysis/compare_auxotrophies/processing.py)
- [figures/ecoli_steadystate.png](../figures/ecoli_steadystate.png)
- [figures/circos/guillen2021](../figures/circos/guillen2021)

**Depends on:** Selected mutant models, experimental auxotrophy/abundance data, simulation runs and compound classifications.

**Suggested resume point:** Resolve the notebook’s experimental-comparison question and identify which figures support the intended claim.

**If something changes:** Changed mutant models, experimental mapping, classification or runs → review affected interaction/abundance results.

[Back to thread index](../THREADS.md)
