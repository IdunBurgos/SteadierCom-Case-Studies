# Sampling convergence

Updated: 2026-12-17

**Scientific stage:** Consolidating

**Implementation stage:** Structured

**Work status:** Active

**Assessment basis (provisional):** The notebooks compare sampling behavior under different constraints, but an accepted sample-size decision is not clearly recorded. Reusable convergence and report functions support Structured. Recent notebook/report changes, including a December 17 notebook modification, suggest Active.

**Evidence snapshot:** Reports present; sample-size decision unconfirmed

**Question:** How much sampling is sufficient for each case study and constraint setting?

**Current evidence:** Separate fixed-growth and fixed-growth-plus-abundance notebooks exist. Sample outputs and HTML reports are present for both studies. Presence of reports does not establish convergence or the accepted production sample count.

**Key files:**

- [notebooks/Step 4.1.1 SteadierCom - determine sampling size - fixed growth and abundance.ipynb](../notebooks/Step%204.1.1%20SteadierCom%20-%20determine%20sampling%20size%20-%20fixed%20growth%20and%20abundance.ipynb)
- [notebooks/Step 4.1.2 SteadierCom - determine sampling size - fixed growth.ipynb](../notebooks/Step%204.1.2%20SteadierCom%20-%20determine%20sampling%20size%20-%20fixed%20growth.ipynb)
- [scripts_python/convergence_test_script.py](../scripts_python/convergence_test_script.py)
- [notebooks/html_reports/Guillen2021](../notebooks/html_reports/Guillen2021)
- [notebooks/html_reports/Venturelli2018](../notebooks/html_reports/Venturelli2018)

**Depends on:** Chosen models, medium, growth/abundance constraints, convergence criteria and sampling code.

**Suggested resume point:** Agree on the target quantities and precision criterion before changing the test method. Review duplicate handling and the report/code resampling discrepancy, then assess the existing samples before deciding whether new simulations are needed.

**If something changes:** Changed model/constraints or sampling method → reassess convergence and downstream simulation settings.

[Back to thread index](../THREADS.md)
