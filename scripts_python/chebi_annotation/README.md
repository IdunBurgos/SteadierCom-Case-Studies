# Metabolite classification

## Process overview

**Blue boxes: inputs · Grey boxes: results · Green box: output files.** Numbered arrows show the steps. Arrows are **black for automation**, **purple for Codex**, and **orange for human review**. Dashed arrows show review between runs.

```mermaid
flowchart TD
    subgraph INPUTS["INPUTS"]
        MODEL["<b>MODEL FILE</b><br/>universe_bacteria.xml.gz"]
        CHEBI[("<b>EXTERNAL DATABASE</b><br/>ChEBI")]
        RULES["<b>RULES FILE</b><br/>metabolite_classification_rules.py"]
        MANUAL["<b>CURATION FILE</b><br/>metabolite_classification_manual.py"]
    end

    subgraph DATA["IN-MEMORY PROCESS"]
        direction TB
        ANNOTATIONS_JOIN(( ))
        EXTRACT["<b>ChEBI IDs for each metabolite</b><br/>Zero, one or several IDs"]
        SEARCH["<b>Candidate class matches</b><br/>Zero, one or several target classes reached"]
        SELECT["<b>Best automatic class</b><br/>One selected match, or an unresolved status"]
        OVERRIDE["<b>Final class</b><br/>Automatic result with any stored overrides<br/>Assignment sources and review flags retained"]
    end

    OUTPUT["<b>OUTPUT FILES</b><br/>classification_report.json - detailed evidence<br/>met_chebi_class.tsv - final annotations, classes and sources"]

    MODEL --- ANNOTATIONS_JOIN
    MANUAL --- ANNOTATIONS_JOIN
    ANNOTATIONS_JOIN -->|"1. Get ChEBI annotations"| EXTRACT
    EXTRACT -->|"2. Search all IDs for one metabolite<br/>Multi-source breadth-first search"| SEARCH
    CHEBI -->|"Parent relationships"| SEARCH
    RULES -->|"Target classes"| SEARCH
    SEARCH -->|"3. Select best match<br/>Group priority, shortest path, then rule order"| SELECT
    RULES -->|"Priorities and rule order"| SELECT
    SELECT -->|"4. Apply class overrides when present"| OVERRIDE
    MANUAL -->|"Stored class overrides"| OVERRIDE
    OVERRIDE -->|"5. Export classification and evidence"| OUTPUT

    %% Keep feedback pointing upward without reversing the layout.
    MANUAL <-.->|"Codex: investigate gaps and propose corrections"| OUTPUT
    MANUAL <-.->|"Human: verify or correct assignments"| OUTPUT

    classDef input fill:#E0F2FE,stroke:#075985,color:#0C4A6E,stroke-width:3px;
    classDef output fill:#DCFCE7,stroke:#166534,color:#14532D,stroke-width:3px;
    classDef step fill:#F8FAFC,stroke:#94A3B8,color:#334155,stroke-width:1px;
    class MODEL,CHEBI,RULES,MANUAL input;
    class OUTPUT output;
    class EXTRACT,SEARCH,SELECT,OVERRIDE step;
    style ANNOTATIONS_JOIN fill:#000000,stroke:#000000,stroke-width:1px;
    style INPUTS fill:#F0F9FF,stroke:#075985,stroke-width:2px;
    style DATA fill:#FFFFFF,stroke:#CBD5E1,stroke-width:1px;
    linkStyle 0,1,2,3,4,5,6,7,8,9,10 stroke:#000000,color:#000000,stroke-width:2px;
    linkStyle 11 stroke:#7C3AED,color:#6D28D9,marker-end:none,stroke-width:2px;
    linkStyle 12 stroke:#EA580C,color:#C2410C,marker-end:none,stroke-width:2px;
```

**Ranking follows the study's grouping choices, not necessarily the most chemically specific class.** Human verification records review; it does not gate active assignments.

## Methodology

**From model annotations to compound classes**

- **Extract ChEBI IDs** from extracellular metabolites in the SBML model, using active manual compound assignments from `metabolite_classification_manual.py` where provided.
- Use a **multi-source breadth-first search** to find classes listed in `metabolite_classification_rules.py` (for example, `CHEBI:33709`, amino acid). All ChEBI IDs for a metabolite serve as starting points in one search.
- Follow only **`is a` relationships** to broader chemical classes; exclude biological roles and conjugate-acid/base relationships.
- Select the best match by **study-defined group priority**, then **shortest path**, then **rule-file order**. This ranking implements the study's grouping choices; it does not guarantee the most chemically specific class.

**Missing or incorrect annotations**

- **Codex-assisted curation** checks model names, formulas, charges and stereochemistry against ChEBI records, supported by model reactions and cross-references where needed. These are stored manual assignments; the classification script does not call Codex.
- **Uncertain compound IDs remain inactive candidates**; only supported broad classes are assigned.
- Use **manual compound annotations** in the automated classification, then apply any **manual class overrides**.

**Review and reporting**

- Store manual IDs, **reasons and sources** in `metabolite_classification_manual.py`.
- Set **`human_verified=True`** only after a person checks that particular compound or class assignment. The flag records review status; **unverified assignments are still used** unless they are inactive candidates.
- The **TSV** identifies the sources of compound annotations and class assignments. The **JSON report** also retains original annotations, search paths and manual changes, and distinguishes missing annotations, unmatched classes and API errors.

## Usage examples

Run from the project root in the `steadiercom_preanalysis` environment.

## Classify metabolites

```python
from scripts_python.chebi_annotation import define_metabolite_classes

# Default examples
define_metabolite_classes.main()

# Selected metabolites
define_metabolite_classes.main(metabolite_ids=["M_glc__D_e", "M_but_e"])

# Detailed output for one metabolite
define_metabolite_classes.main(metabolite_ids=["M_but_e"], verbose=True)

# All extracellular metabolites
define_metabolite_classes.main(all_metabolites=True)
```

## Export reports

Use a directory where the requested output files do not already exist.

```python
# JSON report for selected metabolites
define_metabolite_classes.main(
    metabolite_ids=["M_glc__D_e"],
    report_dir="output/new_chebi_report",
)

# Full JSON report and TSV table
define_metabolite_classes.main(
    all_metabolites=True,
    report_dir="data/generated/chebi_compound_class",
    write_tsv=True,
)
```

## Prepare case-study tables

```python
from scripts_python.chebi_annotation import prepare_files_for_case_studies

prepare_files_for_case_studies.main()
```

## Run tests

```bash
conda run -n steadiercom_preanalysis python -m pytest -q tests/test_define_metabolite_classes.py tests/test_prepare_files_for_case_studies.py
```
