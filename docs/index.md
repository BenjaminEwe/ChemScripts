# ChemScripts

Python helpers that simplify completing exercises from **OpenStax Chemistry 2e**
(chapters 1–20 and 22, excluding 18 and 21).

## Contents

- **Gas Laws** — ideal/combined gas law, Dalton's law, gas density and molar
  mass, kinetic molecular theory, van der Waals equation (`chemscripts.GasLaws`)
- **Acids & Bases** — pH of mixed acid/base solutions with a species database
  (`chemscripts.Titration`)
- **Transition Metals** — crystal-field spin states and magnetic moments
  (`chemscripts.CoordinationComplex`)
- **Redox** — balancing half-reactions and skeleton equations (`chemscripts.Redox`)
- **Electrochemistry** — standard reduction potentials and oxidizing/reducing
  agent strength ranking (`chemscripts.Electrochemistry`)
- **Stoichiometry** — molar mass from a formula string (`chemscripts.MolarMass`)
  and gravimetric analysis (`chemscripts.Stoichiometry`)
- **Solubility** — classifying salts as soluble or insoluble via the solubility
  rules (`chemscripts.Solubility`)
- **Electron Configuration** — ground-state configurations of neutral atoms and
  simple ions (`chemscripts.ElectronConfig`)
- **Lewis Structures** — building and drawing Lewis structures (`chemscripts.LewisStructures`)
- **Coordination Complexes** — d-electron counts and high-spin/low-spin analysis
  (`chemscripts.CoordinationComplex`)
- **Organic Structures** — IUPAC/common names to formulas, SMILES and 2-D
  drawings (`chemscripts.OrganicStructures`)

## Reference

- **Physical constants** — gas constants, Avogadro's number, Faraday
  constant, quantum constants and more, with `importConstants()` printing
  every value and definition (`chemscripts.Constants`)

## Shared infrastructure

A few modules exist purely to support the ones above and hold no
calculations of their own:

- `chemscripts.ChemFormula` — the one chemical-formula parser used everywhere
  (element counts + charge, `^` charge notation, `e^-`). Used by
  `chemscripts.Redox` and `chemscripts.MolarMass`.
- `chemscripts.Validation` — shared numeric input validation
  (`validatePositive`, `validateNonNegative`, `validateNumber`).
- `chemscripts.DatabaseLoader` — shared JSON database loading and custom-entry
  registration behind every `load*Database` and `createCustom*` function.

Everything lives in the `chemscripts` package; every module's public API is
also re-exported at the top level, so `from chemscripts import molarMass` and
`from chemscripts.MolarMass import molarMass` are equivalent. The package is
installed in editable mode (`pip install -e .`), so code changes are picked up
immediately everywhere it is imported.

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
pip install -e .                     # editable install, picks up code changes live
python -m pytest                     # run tests
zensical serve                       # preview this documentation locally
zensical build                       # build static site into site/
```
