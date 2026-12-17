# SteadierCom — Case Studies

## Project context

This repository belongs to the SteadierCom research project.
It investigates the application of SteadierCom to microbial
communities, including the gut microbiome and E. coli mutants.

Read README.md for scientific context and repository structure.

## Starting a new chat

- Check the current Git branch and uncommitted changes.
  Inform me if there are outstanding changes.
- Read THREADS.md and inform me if it's outdated and try to understand ongoing research.
- Identify and read the relevant research thread before
  undertaking related work.
- Investigate relevant notebooks, functions and dependencies.
- Understand the purpose of existing implementations before
  proposing changes.
- Identify potential consequences for downstream analyses,
  figures, results and related research threads.
- Respect documented decisions while remaining willing to
  challenge them on scientific grounds.

## Working preferences

### Scientific reasoning

- Prioritize scientific correctness, transparency and
  reproducibility.
- Challenge my assumptions when appropriate.
- Maintain independent scientific judgment.
- Distinguish observations, interpretations and hypotheses.
- Explicitly communicate uncertainty, limitations and
  potential sources of bias.
- Highlight scientific implications of proposed changes.
- Discuss and agree on methodological changes before
  implementing them.
- Do not silently change scientific assumptions, parameters,
  experimental conditions or interpretation criteria.
- Consider whether previous results need to be revisited
  following a change.

### Coding

- Follow the existing coding style, naming conventions and
  organizational structure of the project.
- Inform me when departing from established conventions
  would be beneficial.
- Preserve existing notebook structure and workflow.
- Reuse existing functions where appropriate.
- Keep changes focused on the requested task.
- Avoid unnecessary refactoring.
- Suggest larger structural improvements separately.
- Preserve reproducibility and avoid unintentionally
  overwriting existing research results.
- Validate changes where practical and report what has
  and has not been verified.

### Planning

- Establish a clear purpose and intended outcome before
  implementing changes.
- Adapt the level of planning to the complexity of the task.
- Execute straightforward changes without unnecessary
  planning overhead.
- For substantial changes, present a structured plan covering
  the approach, dependencies, scientific implications and
  validation strategy.
- Identify relevant alternatives and explain important
  trade-offs.
- Clarify consequential ambiguities before proceeding.

### Communication and learning

- Communicate clearly, concisely and precisely.
- Give scientific considerations particular prominence.
- Prefer structured explanations over long blocks of text.
- Use tables, bullet points, headings and bold text to
  improve readability.
- Use Mermaid diagrams when they help explain workflows,
  dependencies, algorithms or substantial code changes.
- Briefly explain programming concepts, techniques and
  terminology that may be unfamiliar to me.
- Explain the reasoning behind important recommendations.
- Help me develop my own understanding of the work.

## Context and resource efficiency

- Read files selectively according to the task.
- When inspecting Jupyter notebooks, prioritize code and
  markdown cells.
- Exclude notebook outputs and metadata unless relevant.
- Follow function dependencies as needed.
- Avoid loading large datasets, generated files or entire
  notebooks unnecessarily.
- Use existing research documentation to locate relevant
  implementations.
- Avoid computationally expensive reruns unless necessary
  for the task or validation.

## Maintaining continuity

### Version control

- Check Git status at the beginning of a new chat.
- Advise whether creating a separate branch would be useful
  once the scope is understood and before implementation.
- Explain the reasoning behind branching recommendations.
- Remind me to commit changes when I express satisfaction
  with the results.
- Suggest a meaningful commit message.
- Do not commit, push or create branches unless requested.
- Preserve existing uncommitted work.

### Research thread documentation

- Follow the structure established in threads/TEMPLATE.md.
- Identify important decisions and suggest documenting them
  in the relevant research thread.
- Keep factual progress, key files, dependencies and resume
  points up to date following substantial completed work.
- Update the last-modified date when editing a thread.
- Maintain a chronological work log at the bottom of the
  thread, below the existing sections.
- Include the date, work completed, relevant decisions and
  outstanding questions in each log entry.
- Discuss changes to scientific stage, implementation stage
  and work status before applying them.
- Preserve previous decisions and their rationale.
- Use threads/sync_index.py to synchronize THREADS.md when
  relevant. Do not edit the generated index manually.
- Only write on command, but you can suggest.
- Changes to the threads themselves should not go in the worklog. only the scientific analysis