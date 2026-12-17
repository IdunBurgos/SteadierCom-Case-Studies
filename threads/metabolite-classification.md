# Metabolite classification

Updated: 2026-12-17

**Scientific stage:** Publication

**Implementation stage:** Structured

**Work status:** Parked

**Assessment basis:** The classification approach is defined, with rules, manual assignments, export code, documentation and tests separated. The recorded stage is Publication and work status is Parked. Consumer alignment and scientific curation completeness remain review questions. Full regeneration with recorded external-data/environment versions has not been verified, so tests alone do not establish Reproducible or Maintained.

**Evidence snapshot:** Implemented; consumer alignment needs review

**Question:** Which compound class should each extracellular metabolite use?

**Current evidence:** A documented classification workflow, manual curation, report exports and case-study table preparation exist. Pre-analysis reads data/met_chebi_class.tsv; gut results read the Venturelli generated table; E. coli results currently read the global generated table. This difference is observed, not established as a bug. Scientific curation completeness is unconfirmed.

**Key files:**

- [scripts_python/chebi_annotation/README.md](../scripts_python/chebi_annotation/README.md)
- [scripts_python/chebi_annotation/prepare_files_for_case_studies.py](../scripts_python/chebi_annotation/prepare_files_for_case_studies.py)
- [data/generated/chebi_compound_class/met_chebi_class.tsv](../data/generated/chebi_compound_class/met_chebi_class.tsv)
- [data/Guillen2021/generated/met_chebi_class.tsv](../data/Guillen2021/generated/met_chebi_class.tsv)
- [data/Venturelli2018/generated/met_chebi_class.tsv](../data/Venturelli2018/generated/met_chebi_class.tsv)

**Depends on:** Universal-model annotations, ChEBI relationships, rules/manual assignments, and AGORA-to-BiGG mapping.

**Suggested resume point:** Decide whether the differing table sources are intentional, then record the intended consumer for each table.

**If something changes:** Classification changes → regenerate affected case-study tables and review grouped analyses/figures; simulation reruns depend on whether simulation inputs changed.

[Back to thread index](../THREADS.md)
