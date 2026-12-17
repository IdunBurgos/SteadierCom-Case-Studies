# Simulation runs and tool comparisons

Reviewed: 2026-12-17

**Scientific stage:** Consolidating

**Implementation stage:** Structured

**Work status:** Parked

**Assessment basis (provisional):** The main run variants and outputs are established and consumed by the result notebooks. Reusable launch functions and data loaders support Structured, though run provenance is incomplete. Parked is a low-confidence inference: the run notebooks were last modified in September/October, while recent work is concentrated downstream. Continued use of outputs does not prove active work on this thread.

**Evidence snapshot:** Run paths and outputs present; freshness unconfirmed

**Question:** Which simulation outputs should the result notebooks use?

**Current evidence:** Step 3 runs SMETANA/SteadyCom and Step 4.2 launches SteadierCom variants via shell scripts. Output folders separate constraints, pairwise communities and proteome variants. No complete run-to-input freshness record was established in this review.

**Key files:**

- [notebooks/Step 3. SMETANA and SteadyCom - run.ipynb](../notebooks/Step%203.%20SMETANA%20and%20SteadyCom%20-%20run.ipynb)
- [notebooks/Step 4.2. SteadierCom - run SteadierCom for different conditions.ipynb](../notebooks/Step%204.2.%20SteadierCom%20-%20run%20SteadierCom%20for%20different%20conditions.ipynb)
- [scripts_bash](../scripts_bash)
- [functions/data/guillen2021.py](../functions/data/guillen2021.py)
- [functions/data/venturelli2018.py](../functions/data/venturelli2018.py)

**Depends on:** Prepared models/media/community files and the sampling decision.

**Suggested resume point:** Select the outputs intended for the main figures and record their model/medium/settings provenance.

**If something changes:** Input or simulation setting changes → review the selected outputs and every analysis loading them.

[Back to thread index](../THREADS.md)
