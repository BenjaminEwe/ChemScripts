# Documentation Authoring Guide (Zensical)

This guide defines how agents write and update per-subject Markdown pages for the chemistry equation package using **Zensical**. Follow these rules strictly so pages remain consistent, fast to generate, and cleanly rendered.

---

## 1. Workflow & Efficiency Rules (Preventing Doc Bloat)

1. **Scope tightly:** Read only the target subject's source module, function signatures/docstrings, unit tests, and this file. Do not scan unrelated modules or site themes unless required.
2. **Do not touch site config or styling:** Never modify `zensical.toml` (or `mkdocs.yml`), stylesheets, or theme templates unless explicitly instructed in the task.
3. **One subject per pass:** Author or update one equation/subject page at a time. Keep prose concise and practical—document *how to use the function and when the equation applies*, not textbook chapters.
4. **Use metric/SI units by default:** Express physical quantities in standard metric/SI units (`Pa`, `m^3`, `mol`, `K`, `J`, `mol/L`, `s`) unless the equation specifically defines another convention; state units explicitly in tables and examples.
5. **Python naming conventions:** Use descriptive variable names in `camelCase` across all Python code examples and explanations.

---

## 2. Zensical & Markdown Conventions

Zensical builds Markdown pages from `docs/` (configured via `docs_dir` in `zensical.toml`) and supports Python Markdown and Python Markdown Extensions.

* **File placement:** Place each subject page in `docs/subjects/<subjectSlug>.md` (e.g., `docs/subjects/idealGasLaw.md`). Avoid placing both `README.md` and `index.md` in the same folder.
* **Page title & frontmatter:** Include minimal YAML/TOML frontmatter if needed, and start the body with a single `# <Subject Name>` H1 heading.
* **Admonitions & callouts:** Use standard Python Markdown / Material-compatible admonitions (`!!! note`, `!!! warning`) sparingly for assumptions, domain limits, or numerical caveats.
* **Equations:** Write chemical and mathematical equations using MathJax notation — inline with `$...$` and display with `$$...$$` (Arithmatex + MathJax are configured in `zensical.toml`). Keep variable symbols consistent with the variable table.
* **Code fences:** Always tag Python blocks with ```` ```python ```` so syntax highlighting and code extraction work reliably.

---

## 3. Required Page Skeleton

Every subject page **must** use the following exact section order and headings. Do not add extra top-level sections or omit required sections.

```markdown
---
title: <Subject Name>
description: <One-sentence summary of what the module computes and the equation it implements>
---

# <Subject Name>

## Overview
2–4 sentences explaining what physical/chemical relationship is modeled, the governing equation, and key assumptions.

## Variables & Units
| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `...` | ... | ... | ... |

## Examples

### Primary Usage
<Minimal runnable camelCase example computing the main quantity with the variables.>

### Additional Usage & Edge Cases
<Examples such as: one SI-unit run, another focused on unit conversion or solving for a second variable, and invalid/boundary input handling.>

## Limitations & Assumptions
* Bullet points covering validity limits (temperature/pressure/concentration ranges, ideal behavior, equilibrium assumptions) and expected errors/edge cases.