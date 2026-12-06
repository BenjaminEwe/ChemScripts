---
title: Molar Mass from a Formula
description: Computes the molar mass of a chemical species from its formula string, e.g. "C8H10N4O2" or "Pu(NO3)2", with hydrate support and a per-element breakdown.
---

# Molar Mass from a Formula

## Overview

`MolarMass.py` turns a formula string into a molar mass in g/mol. The
formula is parsed with the shared parser (`ChemFormula.parseFormula`),
so any species notation that works there works here too, and masses come
from `AtomicMasses.json` (IUPAC 2021 standard atomic weights; for the
elements with no standard atomic weight — Tc, Pm and the synthetic
elements — the mass number of the longest-lived isotope is used, the
usual textbook convention).

Two functions are provided:

1. **`molarMass(formula)`** — returns the molar mass in g/mol.
2. **`molarMassBreakdown(formula)`** — returns the per-element atom
   counts, mass contributions and percentage mass contributions, so a
   result can be checked by hand the way the textbook does it.

Hydrates are accepted with a dot separator (`CuSO4·5H2O`, `CuSO4.5H2O`
or `CuSO4*5H2O`); each dot-separated part may carry a leading integer
multiplier (`5H2O`). Charges (`SO4^2-`, `Fe^3+`) are allowed and do not
affect the mass. An `atomicMasses` keyword argument overrides or extends
the database per call, e.g. isotopes (`{"D": 2.014}` for heavy water).

## Variables & Units

| Parameter | Meaning | Unit | Notes |
| :--- | :--- | :--- | :--- |
| `formula` | Chemical formula string | text | e.g. `"C8H10N4O2"`, `"Pu(NO3)2"`, `"CuSO4·5H2O"` |
| `atomicMasses` | Optional mass overrides/additions | g/mol per element | Merged over `AtomicMasses.json` for that call only |
| return value | Molar mass | g/mol | `molarMass`; `molarMassBreakdown` returns `element -> (count, massContribution, percentByMass)` |

## Examples

### Primary usage

```python
from chemscripts.MolarMass import molarMass

molarMass("C8H10N4O2")     # caffeine
# 194.194
molarMass("Pu(NO3)2")
# 368.008
molarMass("CuSO4·5H2O")    # hydrate (also CuSO4.5H2O or CuSO4*5H2O)
# 249.677
molarMass("SO4^2-")        # charges do not change the mass
# 96.056
```

### Per-element breakdown

```python
from chemscripts.MolarMass import molarMassBreakdown

molarMassBreakdown("Pu(NO3)2")
# {'N': (2, 28.014, 7.612...),
#  'O': (6, 95.994, 26.085...),
#  'Pu': (1, 244.0, 66.303...)}
sum(contribution for _, contribution, _ in
    molarMassBreakdown("C8H10N4O2").values())
# 194.194
```

Each tuple is `(atomCount, massContribution in g/mol, percentByMass)`;
the percentages always sum to 100 (e.g. in caffeine, C contributes
49.48 % of the mass, H 5.19 %, N 28.85 % and O 16.48 %).

### Isotope / custom masses

```python
from chemscripts.MolarMass import molarMass

# Heavy water, with deuterium supplied for this call only:
molarMass("D2O", atomicMasses={"D": 2.014})
# 18.027
```

## Error Behaviour

* An element with no known atomic mass (e.g. a typo like `"ZzO2"`) raises
  `MolarMassError`, listing the offending symbols and pointing at the
  `atomicMasses` override.
* Malformed formulas raise `FormulaParseError` from the shared parser
  (unbalanced parentheses, leading-zero multipliers, stray characters).
* Stray hydrate separators (`"H2O."`), a zero multiplier
  (`"CuSO4·05H2O"`) or a multiplier with nothing after it (`"H2O·7"`)
  raise `MolarMassError` with a descriptive message.
* `MolarMassError` is a subclass of `ValueError`, so callers can catch
  either.
