---
title: Lewis Structures
description: Builds the Lewis structure of a main-group species from its formula and renders it as an ASCII drawing with lone pairs, bond orders, formal charges and the VSEPR class.
---

# Lewis Structures

## Overview

`drawLewisStructure` constructs the Lewis structure of a main-group
species (molecule or polyatomic ion) from its formula string and returns
a `LewisStructure` object that renders as an ASCII drawing. The
construction follows the textbook algorithm (OpenStax Chemistry 2e,
chapter 8): count valence electrons from the periodic-table group
numbers adjusted for the charge, place single bonds around a central
atom, complete terminal octets, promote terminal lone pairs into
multiple bonds to complete a deficient central octet, and — for a
period-3+ central atom — keep promoting while the central formal charge
is positive (`SO4^2-`, `ClO4^-`). The renderer draws lone pairs as `..`,
bond orders as `-`/`=`/`≡` (horizontal) and `|`/`‖` (vertical), and
formal charges as superscripts, followed by a summary of the electron
bookkeeping and the VSEPR class.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `species` | Formula string of the species, e.g. `"ICl2^-"` | — | Charges use the package caret notation: `^-`, `^2-`, `^+`, `^2+`, `^{2-}` |
| `valenceElectrons` | Optional per-element override of valence electron counts | electrons | e.g. `{"I": 7}`; main-group values come from `ValenceElectrons.json` by default |
| `totalValenceElectrons` | Valence electrons of the species | electrons | `Σ (group number × atom count) − charge` |
| `formalCharge` | Formal charge per atom, `FC = V − N_nonbonding − ½ N_bonding` | — | Always sums to the net charge |
| `vseprClass` | `AXmEn` class of the central atom | — | `None` for diatomic and monatomic species |
| `molecularGeometry` | VSEPR molecular geometry name | — | e.g. `linear`, `tetrahedral`, `T-shaped` |

## Examples

### Primary Usage

Draw the Lewis structure of the dichloroiodate(I) ion:

```python
from chemscripts import printLewisStructure

printLewisStructure("ICl2^-")
```

```text
      ..
   .. .. ..
.. Cl-I⁻-Cl ..
   .. .. ..

Valence electrons: 22 = 7 (I) + 2×7 (Cl) − 1 (for the −1 charge)
Bonds: Cl–I ×2 (single)
Lone pairs: I: 3, Cl: 3
Formal charges: I: -1, Cl: 0 (×2) (sum -1 = net charge)
Shape: AX2E3 → linear
Note: The central I atom is hypervalent (10 electrons), which is allowed
because it is in period 5 or higher.
```

The returned `LewisStructure` can also be used programmatically:

```python
from chemscripts import drawLewisStructure

structure = drawLewisStructure("SO4^2-")
print(structure.totalValenceElectrons)   # 32
print(structure.bondOrderSum(0))         # 6  (two single + two double S-O bonds)
print(structure.electronCount(0))        # 12 (hypervalent sulfur)
print(structure.molecularGeometry)       # tetrahedral
```

### Additional Usage & Edge Cases

Multiple-bond promotion and formal-charge minimisation:

```python
from chemscripts import drawLewisStructure

print(drawLewisStructure("CO2").toAscii())    # O=C=O with two lone pairs per O
print(drawLewisStructure("N2").toAscii())     # N≡N, one lone pair per N
print(drawLewisStructure("ClO4^-").toAscii()) # three Cl=O double bonds, one O⁻
```

Oxyacids put their hydrogens on the terminal oxygen atoms automatically:

```python
print(drawLewisStructure("H2SO4").toAscii())
# O=S=O core with two O-H arms, all formal charges zero.
```

Species where the hydrogen placement is ambiguous from the formula alone
(`CH2O` vs `H2CO3`) are resolved by building both candidate placements
and keeping the one with the smaller total formal charge.

Invalid input fails hard with a descriptive `LewisStructureError`:

```python
from chemscripts import LewisStructureError, drawLewisStructure

drawLewisStructure("NO")     # LewisStructureError: odd number of valence electrons
drawLewisStructure("H2O2")   # LewisStructureError: chain topology not supported
drawLewisStructure("MnO4^-") # LewisStructureError: main-group elements only
```

`printLewisStructure` is the friendly front-end: it never raises for an
unsupported species and prints a short note instead (e.g. that a species
has odd unpaired electrons — a radical — and is not supported). Only
malformed formula strings still raise (`FormulaParseError`).

## Limitations & Assumptions

* Only **main-group elements** are supported (no transition metals or
  f-block); the valence-electron database covers periods 1-7.
* **Odd-electron (radical) species** such as `NO` or `NO2` are rejected.
* Only **star topologies** (one central atom bonded to all terminals,
  plus O-H/N-H hydrogens) can be inferred. Chains such as `H2O2`,
  `N2O`, `I3^-` or `C2H6` are rejected because the bonding topology
  cannot be determined from a formula alone.
* The ASCII drawing supports up to **6 atoms around the central atom**;
  building larger structures works, only rendering fails.
* Resonance is reported as a note (one contributor is drawn), not
  enumerated; the resonance placement shown follows the promotion order
  (lowest bond order, then lowest electronegativity first).
* Period-3+ central atoms may be hypervalent (expanded octets);
  period-2 atoms are hard-limited to 8 electrons and hydrogen to 2.
* For oxyacids the O-H placement is a heuristic scored by formal
  charges — it reproduces the textbook structures (`H2SO4`, `HNO3`,
  `H3PO4`, `H2CO3`, `HClO4`), but exotic species may need the
  `valenceElectrons` override or manual inspection.
