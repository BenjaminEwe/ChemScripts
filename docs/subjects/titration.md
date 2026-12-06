---
title: Titration pH
description: Computes the pH of mixing two acid/base solutions from a species database with a charge-balance root finder.
---

# Titration pH

## Overview

`Titration.computeResultingPh` mixes two acid/base solutions and computes the
resulting pH. It dilutes each solution's analytical concentration into the
combined volume, then solves the full charge-balance equation (including
water autoionization and weak-species equilibria) by bisection:

$$
[H^+] + [\text{BH}^+] + c_\text{strong base}
= [OH^-] + [\text{A}^-] + c_\text{strong acid}
$$

Species are looked up (case-insensitively) in `TitrationSpecies.json`, which
defines each species as a strong/weak acid or base with an optional
dissociation constant. Strong/weak species may be mixed freely; pairs of
*distinct* weak acids (or weak bases) are not supported.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `speciesName` | Name in the species database | text | Case-insensitive, e.g. `"CH3COOH"` |
| `concentrationMolPerL` | Analytical concentration | mol/L | ≥ 0 (a pure-water solution is allowed) |
| `volumeMl` | Solution volume | mL | ≥ 0; total volume must be > 0 |
| `speciesDatabase` | Loaded database | mapping | Defaults to `knownSpeciesStrengths` |
| `waterIonProduct` | $K_w$ | dimensionless | Defaults to `1.0e-14` |
| `dissociationConstant` | $K_a$ or $K_b$ | dimensionless | Required for weak species; forbidden for strong |

## Examples

### Primary Usage

```python
from chemscripts.Titration import SolutionInput, computeResultingPh

aceticAcidSol = SolutionInput(
    speciesName="CH3COOH",
    concentrationMolPerL=0.10,
    volumeMl=50.0,
)

naohSol = SolutionInput(
    speciesName="NaOH",
    concentrationMolPerL=0.10,
    volumeMl=25.0,
)

# 50 mL of 0.10 M CH3COOH + 25 mL of 0.10 M NaOH (half equivalence point)
halfEquivalencePh = computeResultingPh(aceticAcidSol, naohSol)
# 4.7452 -> close to pKa of acetic acid (4.74), as expected
```

### Additional Usage & Edge Cases

```python
from chemscripts.Titration import (
    SolutionInput, computeResultingPh, createCustomSpecies, loadSpeciesDatabase,
)

# Full equivalence point of the same titration
fullEquivalencePh = computeResultingPh(
    aceticAcidSol,
    SolutionInput("NaOH", 0.10, 50.0),
)
# 8.7219 -> basic, because acetate is a weak base

# Strong acid + strong base to neutralization
neutralPh = computeResultingPh(
    SolutionInput("HCl", 0.01, 100.0),
    SolutionInput("NaOH", 0.01, 100.0),
)  # 7.0

# Register a species that is not in the JSON database
createCustomSpecies(
    speciesName="lactic acid",
    kind="acid",
    isStrong=False,
    dissociationConstant=1.4e-4,
)
lacticPh = computeResultingPh(
    SolutionInput("lactic acid", 0.05, 25.0),
    SolutionInput("KOH", 0.05, 25.0),
)

# Use a custom database file instead of TitrationSpecies.json
customDatabase = loadSpeciesDatabase("mySpecies.json")

# Weak acid + weak base is supported (each side has at most one weak species)
hfWithAmmoniaPh = computeResultingPh(
    SolutionInput("HF", 0.1, 10.0),
    SolutionInput("NH3", 0.1, 10.0),
)  # 6.2142

# Invalid input fails hard
computeResultingPh(SolutionInput("CH3COOH", 0.1, 10.0), SolutionInput("HCOOH", 0.1, 10.0))
# ValueError: Mixing two distinct weak acids is not supported.

computeResultingPh(SolutionInput("HCl", 0.1, 10.0), SolutionInput("HBr", 0.1, 10.0))
# 1.0 -> two strong acids simply add

computeResultingPh(SolutionInput("unicornium", 0.1, 10.0), SolutionInput("NaOH", 0.1, 10.0))
# KeyError: unknown species 'unicornium'
```

!!! note
    The constraint is one weak acid **and** one weak base at most per
    mixture. Combining a weak acid with a weak base is fine; combining two
    distinct weak acids (or two distinct weak bases) is rejected.

## Limitations & Assumptions

* Exactly two solutions are mixed; a titration curve must be built by
  sweeping the second solution's `volumeMl` yourself.
* At most one weak acid and one weak base participate; mixing two distinct
  weak acids (or two distinct weak bases) raises `ValueError`.
* Monoprotic chemistry only — polyprotic species (`H2CO3`, `H3PO4`, `H2S`) are
  treated with a single effective constant.
* Activities equal concentrations; ionic strength effects are ignored.
* The result is rounded to 4 decimal places.
