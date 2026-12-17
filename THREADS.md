# Research threads

[Copyable template](threads/TEMPLATE.md) · [Stage definitions](#stage-definitions)

<!-- thread-index:start -->

<table>
<thead><tr><th>Thread</th><th>Scientific stage</th><th>Implementation stage</th><th>Work status</th></tr></thead>
<tbody>
<tr><td><a href="threads/models-and-preanalysis.md">Models, medium and auxotrophies</a></td>
<td bgcolor="#dcfce7" style="background-color: #dcfce7; color: #14532d; padding: 8px 12px;">Publication</td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Structured</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/metabolite-classification.md">Metabolite classification</a></td>
<td bgcolor="#dcfce7" style="background-color: #dcfce7; color: #14532d; padding: 8px 12px;">Publication</td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Structured</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/sampling-convergence.md">Sampling convergence</a></td>
<td bgcolor="#ede9fe" style="background-color: #ede9fe; color: #4c1d95; padding: 8px 12px;">Consolidating</td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Structured</td>
<td bgcolor="#dcfce7" style="background-color: #dcfce7; color: #14532d; padding: 8px 12px;">Active</td>
</tr>
<tr><td><a href="threads/simulation-runs.md">Simulation runs and tool comparisons</a></td>
<td bgcolor="#ede9fe" style="background-color: #ede9fe; color: #4c1d95; padding: 8px 12px;">Consolidating</td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Structured</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/gut-results.md">Gut microbiome results</a></td>
<td bgcolor="#ede9fe" style="background-color: #ede9fe; color: #4c1d95; padding: 8px 12px;">Consolidating</td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Structured</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/ecoli-results.md">E. coli main results</a></td>
<td bgcolor="#ede9fe" style="background-color: #ede9fe; color: #4c1d95; padding: 8px 12px;">Consolidating</td>
<td bgcolor="#ffedd5" style="background-color: #ffedd5; color: #7c2d12; padding: 8px 12px;">Prototype</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/38-mutants.md">38-mutant community</a></td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Exploratory</td>
<td bgcolor="#ffedd5" style="background-color: #ffedd5; color: #7c2d12; padding: 8px 12px;">Prototype</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/abundance-sensitivity.md">Abundance sensitivity and co-growth</a></td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Exploratory</td>
<td bgcolor="#ffedd5" style="background-color: #ffedd5; color: #7c2d12; padding: 8px 12px;">Prototype</td>
<td bgcolor="#fef3c7" style="background-color: #fef3c7; color: #713f12; padding: 8px 12px;">Parked</td>
</tr>
<tr><td><a href="threads/archived-analysis.md">Earlier analyses and network topology</a></td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Evaluating</td>
<td bgcolor="#dbeafe" style="background-color: #dbeafe; color: #1e3a8a; padding: 8px 12px;">Structured</td>
<td bgcolor="#e5e7eb" style="background-color: #e5e7eb; color: #1f2937; padding: 8px 12px;">Closed</td>
</tr>
</tbody>
</table>

<!-- thread-index:end -->

The table reflects the labels recorded in each thread. Assessment notes distinguish documented status from evidence about results and reproducibility; labels alone do not establish validation or input/output freshness.

## Stage definitions

Choose each label independently. Exploratory work can have reproducible code; publication work can have prototype code. Stages can move backwards as questions change.

### Scientific stage

| Stage | Meaning |
|---|---|
| 🟡 Exploratory | Testing ideas; the question or approach may change |
| 🔵 Evaluating | Comparing approaches and checking evidence |
| 🟣 Consolidating | Settling conclusions and choosing results |
| 🟢 Publication | Preparing or maintaining results used in the paper |

### Implementation stage

| Stage | Meaning |
|---|---|
| 🟠 Prototype | Working experiment; manual steps and rough code |
| 🔵 Structured | Clear organization and reusable functions |
| 🟣 Reproducible | Inputs, settings and run steps are recorded; results can be regenerated |
| 🟢 Maintained | Reproducible, with checks protecting important behavior |

### Work status

| Status | Meaning |
|---|---|
| 🟢 Active | Currently being worked on |
| 🟡 Parked | Paused; record why and where to resume |
| ⚫ Closed | Finished or deliberately stopped; record the outcome or reason |

⚪ “Unassessed” means a label has not been chosen yet. These labels describe the work; every thread need not pass through every stage.

## How to use this

Edit the three labels in each thread file; this table is generated from them. Copy the template to a new `.md` file in `threads/` and fill in its title and labels to include it automatically. Do not edit the generated table directly. Keep labels in thread files as plain text; the index adds cell background colors automatically. This uses an embedded HTML table; colors require a Markdown preview that permits inline HTML styles.

Keep it synchronized while working (stop with Ctrl+C):

```bash
python threads/sync_index.py --watch
```

For a one-time refresh, run `python threads/sync_index.py`. Use `--check` to check without changing anything. The watcher runs only while that command is running; restart it in a new session. Invalid or unfinished labels leave the index unchanged and print an explanation.

Only the table is updated. Stage definitions and other notes remain untouched. The script copies labels; it does not infer stages from the narrative.
