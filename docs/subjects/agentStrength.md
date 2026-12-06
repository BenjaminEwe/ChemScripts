---
title: Reducing & Oxidizing Agent Strength
description: Ranks species as reducing or oxidizing agents from standard reduction potentials (OpenStax Chemistry 2e, Chapter 17).
---

# Reducing & Oxidizing Agent Strength

## Overview

`Electrochemistry.py` answers the exercise type *"Rank these species as reducing agents"* (or oxidizing agents) by classifying each listed species against a database of **standard reduction half-reactions** and ranking with the standard reduction potentials $E^\circ$ (OpenStax Chemistry 2e appendix *Standard Electrode (Half-Cell) Potentials*, aqueous solution, 25 °C, stored in `StandardReductionPotentials.json`).

The classification rule is the textbook one:

- A species can donate electrons — act as a **reducing agent** — only if it is the **reduced** form of a known couple (e.g. the metal $\mathrm{K}$ in $\mathrm{K^+/K}$). Its strength is $E^\circ$ of that couple: **the more negative $E^\circ$, the stronger the reducing agent**.
- A species can accept electrons — act as an **oxidizing agent** — only if it is the **oxidized** form of a known couple (e.g. $\mathrm{Pb^{2+}}$ in $\mathrm{Pb^{2+}/Pb}$). Its strength is the same $E^\circ$: **the more positive $E^\circ$, the stronger the oxidizing agent**.
- Species that are only known in the opposite role (e.g. the ions $\mathrm{Pb^{2+}}$ and $\mathrm{Mg^{2+}}$ in a reducing-agent question) or that are unknown to the database are **not ranked**; the result reports each of them with a one-sentence reason instead, so the answer can be checked by hand.

A species may appear in several couples ($\mathrm{Fe^{2+}}$ is the reduced form of $\mathrm{Fe^{3+}/Fe^{2+}}$ and the oxidized form of $\mathrm{Fe^{2+}/Fe}$). For a reducing-agent ranking its strength is the couple in which it is most easily oxidized (the *lowest* $E^\circ$); for an oxidizing-agent ranking it is the *highest* $E^\circ$.

## Variables & Units

| Symbol / Parameter | Meaning | Unit | Notes |
| :--- | :--- | :--- | :--- |
| `species` | List of species strings, e.g. `["Pb^2+", "Mg", "K"]` | - | Caret charge notation (`"Mg^2+"`); bare signs (`"Ag+"`) accepted |
| `couples` | Optional replacement couple database | - | Dict couple id → `RedoxCouple`, as returned by `loadCoupleDatabase` |
| `ranking.ranked[i].species` (result) | Canonical species string | - | |
| `ranking.ranked[i].potential` (result) | Deciding standard reduction potential $E^\circ$ | V | More negative ⇒ stronger reducing agent |
| `ranking.ranked[i].couple` (result) | The `RedoxCouple` used | - | `.halfReaction` shows the balanced half-reaction |
| `ranking.notAgents[i].reason` (result) | Why the species is not ranked | - | Oxidized form / unknown to the database |
| `ranking.strongest` (result) | The strongest agent found | - | |
| `str(ranking)` | Formatted multi-line report | - | |

## Examples

### Primary Usage

Rank $\mathrm{Pb^{2+}}$, $\mathrm{Mg}$, $\mathrm{K}$, $\mathrm{Mg^{2+}}$, $\mathrm{Pt}$ as reducing agents:

```python
from chemscripts import rankReducingAgents

ranking = rankReducingAgents(["Pb^2+", "Mg", "K", "Mg^2+", "Pt"])
print(ranking)
```

Output:

```text
Reducing agents, strongest first (lowest E° first):
  1. K          E° = -2.931 V   (K^+ + e^- -> K)
  2. Mg         E° = -2.372 V   (Mg^2+ + 2e^- -> Mg)
  3. Pt         E° = +1.200 V   (Pt^2+ + 2e^- -> Pt)
Not reducing agents:
  - Pb^2+: it is the oxidized form of the couple(s) Pb2+/Pb; it can only gain electrons, so it acts as an oxidizing agent, not a reducing agent.
  - Mg^2+: it is the oxidized form of the couple(s) Mg2+/Mg; it can only gain electrons, so it acts as an oxidizing agent, not a reducing agent.
```

Just the names, strongest first:

```python
from chemscripts import reducingAgents

reducingAgents(["Pb^2+", "Mg", "K", "Mg^2+", "Pt"])
```

Output:

```text
['K', 'Mg', 'Pt']
```

### Oxidizing agents

The mirror ranking — the more positive $E^\circ$, the stronger the oxidizing agent:

```python
from chemscripts import rankOxidizingAgents

ranking = rankOxidizingAgents(["MnO4^-", "Cr2O7^2-", "O2", "I2"])
ranking.agents
```

Output:

```text
['MnO4^-', 'Cr2O7^2-', 'O2', 'I2']
```

### Custom couples

Unknown species can be ranked by registering a couple for the session:

```python
from chemscripts import createCustomCouple, rankReducingAgents

createCustomCouple("XeO3", "Xe", 1.24)
rankReducingAgents(["Xe"]).agents
```

Output:

```text
['Xe']
```

The couple is validated on registration (the pair must balance as a reduction half-reaction, the direction is checked), and duplicates of built-in couples are rejected.

## Source Data

`StandardReductionPotentials.json` stores the built-in couples (48 entries) with their $E^\circ$ values exactly as printed in the OpenStax Chemistry 2e appendix; the electron counts and the display half-reactions are derived automatically by balancing each couple. Conditional values carry a `note` (e.g. $\mathrm{Co^{3+}/Co^{2+}}$ measured in 2 M $\mathrm{H_2SO_4}$, the hypochlorite couple in basic solution).
