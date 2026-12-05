# ChemScripts

Python helpers that simplify completing exercises from **OpenStax Chemistry 2e**
(chapters 1–20 and 22, excluding 18 and 21).

## Contents

- **Gas Laws** — ideal/combined gas law, Dalton's law, gas density and molar
  mass, kinetic molecular theory, van der Waals equation (`GasLaws.py`)
- **Acids & Bases** — pH of mixed acid/base solutions with a species database
  (`Titration.py`)
- **Transition Metals** — crystal-field spin states and magnetic moments
  (`CoordinationComplex.py`)
- **Redox** — balancing half-reactions and skeleton equations (`Redox.py`)
- **Stoichiometry** — molar mass from a formula string (`MolarMass.py`)

## Shared infrastructure

A few modules exist purely to support the ones above and hold no
calculations of their own:

- `ChemFormula.py` — the one chemical-formula parser used everywhere
  (element counts + charge, `^` charge notation, `e^-`). Used by
  `Redox.py` (which re-exports `parseFormula`) and `MolarMass.py`.
- `Validation.py` — shared numeric input validation
  (`validatePositive`, `validateNonNegative`, `validateNumber`).
- `DatabaseLoader.py` — shared JSON database loading and custom-entry
  registration behind every `load*Database` and `createCustom*` function.

## Conventions

All functions follow these project-wide rules:

- Units are fixed per function and documented in each page's variable table
  (e.g., pressures in atm, volumes in L, temperatures in K).
- Functions **fail hard**: invalid or physically impossible input raises a
  descriptive `ValueError`/`KeyError` instead of returning a wrong answer.
- Species and constants live in small JSON databases (e.g.,
  `TitrationSpecies.json`, `VanderwaalsConstants.json`); custom entries can be
  registered per session (e.g., `createCustomSpecies`, `createCustomGas`).

## Development

```bash
python -m pytest                     # run tests
zensical serve                       # preview this documentation locally
zensical build                       # build static site into site/
```
