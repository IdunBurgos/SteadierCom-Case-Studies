# 38-mutant community

Reviewed: 2026-12-17

**Scientific stage:** Exploratory

**Implementation stage:** Prototype

**Work status:** Parked

**Assessment basis (provisional):** Step å.1 contains hypotheses, conditional next steps and individual growth investigations; the shell runner currently requests only two samples. The workflow remains largely notebook-driven, despite reusing model helpers. The notebook was modified December 17, suggesting Active with lower confidence because a file timestamp can reflect saving or moving rather than scientific progress.

**Evidence snapshot:** Exploratory code and input present; outcome unconfirmed

**Question:** Can the community analysis be extended to all 38 mutants, and what changes?

**Current evidence:** Step å.1 generates communities_38.tsv in cell 23 and investigates growth, biomass composition and individual mutants. steadiercom_ecoli_38.sh references that input; its current settings are samples=2 and growth=0.221. A final scientific conclusion is not established by these files.

**Daniel's subset simulation:** `notebooks/38_strains.ipynb` was contributed by Daniel Machado in commit `af394cd`. It draws 30 random communities of 10 strains from the 38-strain model pool and requests 30 SteadierSample solutions per community, with growth=0.221 and allocation=True. It uses the generated M9 medium with max_uptake=1000 and glucose uptake capped at 10. This is a separate subset experiment, not a replacement for the all-38 runner above. Its plotted mean abundance excludes communities where a strain is absent (`skipna=True`). No random seed is set, so repeat runs can differ.

Run the notebook from `notebooks/`; its figure is saved to `../figures/ecoli_38_strains.png`. The committed figure is Daniel's supplied result, not a rerun performed during integration. Integration added the missing `random.sample` import and aligned the figure output path.

**Key files:**

- [Daniel's 38-strain pool subset analysis](../notebooks/38_strains.ipynb)
- [Daniel's supplied abundance figure](../figures/ecoli_38_strains.png)
- [notebooks/Step å.1 Further analysis of E.coli mutants - 38 mutant models.ipynb](../notebooks/Step%20%C3%A5.1%20Further%20analysis%20of%20E.coli%20mutants%20-%2038%20mutant%20models.ipynb)
- [data/Guillen2021/generated/communities_38.tsv](../data/Guillen2021/generated/communities_38.tsv)
- [scripts_bash/steadiercom_ecoli_38.sh](../scripts_bash/steadiercom_ecoli_38.sh)
- [models/Guillen2021/strains](../models/Guillen2021/strains)

**Depends on:** Mutant definitions, medium, community selection and an appropriate sampling choice.

**Suggested resume point:** Review the growth checks and establish whether the current shell settings are exploratory or intended for the comparison.

**If something changes:** Changed strain set → regenerate the community definition; changed models/medium → review the 38-mutant simulations.

[Back to thread index](../THREADS.md)
