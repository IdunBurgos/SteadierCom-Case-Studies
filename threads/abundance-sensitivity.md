# Abundance sensitivity and co-growth

Reviewed: 2026-12-17

**Scientific stage:** Exploratory

**Implementation stage:** Prototype

**Work status:** Parked

**Assessment basis (provisional):** Growth/proteome sweeps and co-growth checks remain exploratory, without a recorded conclusion. Reusable co-growth helpers exist, but the combined workflow is still split across experimental notebooks, including a saved API-mismatch error. Parked is a low-confidence inference from October notebook dates and the absence of visible recent changes; no explicit decision to pause was found.

**Evidence snapshot:** Exploratory outputs present; conclusions unconfirmed

**Question:** How do growth and proteome assumptions affect abundance predictions?

**Current evidence:** Step å.2 writes and reloads abundance-envelope tables while varying growth and w_R, and compares results_we_test abundance files. Step å.3 builds a co-growth matrix from those runs. No final interpretation or decision to park this work is recorded here.

**Key files:**

- [notebooks/Step å.2. Further analysis of E. coli mutants - RA prediction at different growth.ipynb](../notebooks/Step%20%C3%A5.2.%20Further%20analysis%20of%20E.%20coli%20mutants%20-%20RA%20prediction%20at%20different%20growth.ipynb)
- [notebooks/Step å.3. test.ipynb](../notebooks/Step%20%C3%A5.3.%20test.ipynb)
- [scripts_bash/steadiercom_ecoli_we_test.sh](../scripts_bash/steadiercom_ecoli_we_test.sh)
- [functions/analysis/abundance_analysis/co_growth.py](../functions/analysis/abundance_analysis/co_growth.py)
- [output/Guillen2021/results_steadiercom/abundance_envelopes](../output/Guillen2021/results_steadiercom/abundance_envelopes)

**Depends on:** Selected models/media, growth/proteome assumptions, abundance-envelope code and comparison runs.

**Suggested resume point:** Choose the sensitivity comparison that matters for the main claim, then record the result or why it remains inconclusive.

**If something changes:** Changed assumptions/models → review envelope tables, sampled abundances and co-growth analysis.

[Back to thread index](../THREADS.md)
