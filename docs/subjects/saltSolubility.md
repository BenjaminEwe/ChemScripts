---
title: Salt Solubility
description: Classifies ionic salts as soluble or insoluble using the OpenStax Chemistry 2e solubility guidelines (Table 4.1).
---

# Salt Solubility

## Overview

`Solubility.py` answers the exercise type *"Which of these N salts are (very) soluble?"* by applying the **solubility guidelines for ionic compounds in water** (OpenStax Chemistry 2e, Table 4.1).  The textbook guidelines are binary — **soluble** or **insoluble** — and every salt the table calls soluble is soluble enough to count as "(very) soluble" in such questions, so `solubleSalts` returns exactly those.

Internally each salt formula is first **split into a cation and an anion** by charge balancing against the ion database `SolubilityIons.json`, then the rules in `SolubilityRules.json` (in file order) decide the outcome:

1. **Cation rule** — salts of the group 1 cations ($\mathrm{Li^+}$, $\mathrm{Na^+}$, $\mathrm{K^+}$, $\mathrm{Rb^+}$, $\mathrm{Cs^+}$) and of $\mathrm{NH_4^+}$ are soluble, with no exceptions.
2. **Anion rules** — otherwise the first rule matching the anion decides, checking its **exception cations**:

| Anion(s) | General outcome | Exceptions (insoluble) |
| :--- | :--- | :--- |
| $\mathrm{Cl^-}$, $\mathrm{Br^-}$, $\mathrm{I^-}$ | soluble | $\mathrm{Ag^+}$, $\mathrm{Hg_2^{2+}}$, $\mathrm{Pb^{2+}}$ |
| $\mathrm{F^-}$ | soluble | group 2 cations, $\mathrm{Pb^{2+}}$, $\mathrm{Fe^{3+}}$ |
| $\mathrm{NO_3^-}$, $\mathrm{ClO_3^-}$, $\mathrm{C_2H_3O_2^-}$, $\mathrm{HCO_3^-}$ | soluble | none |
| $\mathrm{SO_4^{2-}}$ | soluble | $\mathrm{Ag^+}$, $\mathrm{Ba^{2+}}$, $\mathrm{Ca^{2+}}$, $\mathrm{Hg_2^{2+}}$, $\mathrm{Pb^{2+}}$, $\mathrm{Sr^{2+}}$ |
| $\mathrm{CO_3^{2-}}$, $\mathrm{CrO_4^{2-}}$, $\mathrm{PO_4^{3-}}$, $\mathrm{S^{2-}}$ | insoluble | group 1 cations, $\mathrm{NH_4^+}$ |
| $\mathrm{OH^-}$ | insoluble | group 1 cations, $\mathrm{Ba^{2+}}$ |

Every result carries the deciding rule and a one-sentence reason, so the answer can be checked by hand.

## Variables & Units

| Symbol / Parameter | Meaning | Unit | Notes |
| :--- | :--- | :--- | :--- |
| `formula` | Neutral salt formula, e.g. `"PbCl2"` | - | Hydrates accepted (`"CuSO4·5H2O"` → classified as anhydrous salt) |
| `formulas` | List of salt formulas | - | Input of the batch helpers |
| `result.formula` (result) | Canonical anhydrous salt formula | - | |
| `result.cation` / `result.anion` (result) | Canonical ion formulas of the split | - | Caret charge notation, e.g. `"SO4^2-"` |
| `result.cationCount` / `result.anionCount` (result) | Ions per formula unit | - | e.g. 2 and 3 for $\mathrm{Fe_2(SO_4)_3}$ |
| `result.solubility` (result) | `"soluble"` or `"insoluble"` | - | Per Table 4.1 |
| `result.rule` (result) | Key of the deciding rule | - | |
| `result.reason` (result) | One-sentence justification | - | Cites the guideline and exceptions |
| `result.isSoluble` (result) | Boolean convenience property | - | |

## Examples

### Primary Usage

The eight-salt question: which of $\mathrm{AgNO_3}$, $\mathrm{CaCO_3}$, $\mathrm{PbCl_2}$, $\mathrm{K_2S}$, $\mathrm{BaSO_4}$, $\mathrm{Mg(OH)_2}$, $\mathrm{Na_3PO_4}$, $\mathrm{Fe(OH)_3}$ are (very) soluble?

```python
from chemscripts import solubleSalts, insolubleSalts

salts = ["AgNO3", "CaCO3", "PbCl2", "K2S", "BaSO4",
         "Mg(OH)2", "Na3PO4", "Fe(OH)3"]

solubleSalts(salts)
```

Output:

```text
['AgNO3', 'K2S', 'Na3PO4']
```

`insolubleSalts(salts)` returns the complementary list
`['CaCO3', 'PbCl2', 'BaSO4', 'Mg(OH)2', 'Fe(OH)3']`.

### Additional Usage & Edge Cases

`saltSolubility` classifies one salt and explains the decision:

```python
from chemscripts import saltSolubility

result = saltSolubility("PbCl2")
print(result.solubility)   # insoluble
print(result.cation, result.anion, result.cationCount, result.anionCount)
# Pb^2+ Cl^- 1 2
print(result.reason)
# chloride, bromide and iodide salts are soluble, except those of Ag+,
# Hg2^2+ and Pb2+ (Table 4.1); lead(II) ion (Pb^2+) is a listed exception
# cation (Ag^+, Hg2^2+, Pb^2+), so the salt is insoluble.
```

`solubilityReport` formats a whole list, one line per salt:

```python
from chemscripts import solubilityReport

print(solubilityReport(["Ba(OH)2", "CaF2", "Fe2(SO4)3"]))
```

Output:

```text
Ba(OH)2    SOLUBLE    hydroxide salts are insoluble, except those of the group 1 cations and Ba2+ (Table 4.1); barium ion (Ba^2+) is a listed exception cation (Ba^2+), so the salt is soluble.
CaF2       INSOLUBLE  fluoride salts are soluble, except those of the group 2 metal cations, Pb2+ and Fe3+ (Table 4.1); calcium ion (Ca^2+) belongs to an exception group (group 2 metal cation), so the salt is insoluble.
Fe2(SO4)3  SOLUBLE    sulfate salts are soluble, except those of Ag+, Ba2+, Ca2+, Hg2^2+, Pb2+ and Sr2+ (Table 4.1); iron(III) ion (Fe^3+) is not among the exceptions (Ag^+, Ba^2+, Ca^2+, Hg2^2+, Pb^2+, Sr^2+).
```

Hydrates are classified as their anhydrous salt, and an ion missing from the database can be registered at runtime (see `createCustomIon`):

```python
from chemscripts import createCustomIon, saltSolubility

saltSolubility("CuSO4·5H2O").formula   # 'CuSO4' — hydrate suffix stripped
createCustomIon("NO2^-", "anion")      # then e.g. saltSolubility("KNO2") works
```

## Limitations & Assumptions

* The classification is **qualitative and textbook-level** (Table 4.1): it cannot distinguish "very soluble" from "moderately soluble", and it ignores temperature and common-ion effects.  Real salts near the borderline (e.g. $\mathrm{CaSO_4}$, $\mathrm{Ag_2SO_4}$, $\mathrm{PbCl_2}$) are only "sparingly" insoluble/soluble in reality.
* Only **ionic salts** can be classified: the input must be a neutral formula that splits charge-balanced into two database ions.  Molecular compounds, complex ions and acids/bases outside the database raise a `SolubilityError` (fail hard, guideline 1).
* The packaged ion database covers the Table 4.1 ions plus common transition-metal cations; `HSO4^-` is included as a bisulfate addition so salts like $\mathrm{KHSO_4}$ classify as soluble.  Unknown ions are added with `createCustomIon(formula, kind, groups=...)`.
* Rule evaluation order (cation rule first, then anion rules in file order) matters only for artificial inputs; for real salts the table's rules are unambiguous.
