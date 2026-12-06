---
title: Crystal-Field Spin States
description: Predicts high- vs. low-spin configurations of coordination complexes from the metal, its oxidation state and the ligands, with an ASCII crystal-field diagram.
---

# Crystal-Field Spin States

## Overview

`CoordinationComplex.analyzeComplex` applies crystal-field theory to a
transition-metal coordination complex. From the metal, its oxidation state
(or the overall complex charge) and the ligands, it determines:

* the d-electron count of the metal ion (`group − oxidationState`),
* whether the complex is **high-spin** or **low-spin**,
* the orbital occupation ($t_{2g}^x e_g^y$ for octahedral, $e^x t_2^y$ for
  tetrahedral, or the five square-planar levels),
* the number of unpaired electrons and the spin-only magnetic moment
  $\mu = \sqrt{n(n+2)}$ BM,
* and renders an ASCII crystal-field splitting diagram.

The spin decision follows the standard textbook rules: strong-field ligands
(make $\Delta_o$ exceed the pairing energy) give low-spin configurations for
octahedral $d^4$–$d^7$; weak-field ligands give high-spin ones. Octahedral
$d^0$–$d^3$ and $d^8$–$d^10$ have the same filling either way; tetrahedral
complexes are always high-spin ($\Delta_t \approx \tfrac{4}{9}\Delta_o$ is
never larger than the pairing energy); square-planar complexes are treated
as always low-spin.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `metal` | Metal symbol or `TransitionMetal` | text | From `TransitionMetals.json`, case-insensitive; see `createCustomMetal` |
| `ligands` | Ligand names / `Ligand` / `(ligand, count)` tuples | text | From `Ligands.json`, case-insensitive; see `createCustomLigand` |
| `charge` | Overall complex charge | dimensionless | Give this **or** `oxidationState`, not inconsistent both |
| `oxidationState` | Metal oxidation state | dimensionless | Alternative to `charge` |
| `geometry` | `'octahedral'`, `'tetrahedral'`, `'squarePlanar'` | — | Inferred from coordination number if omitted (6 → octahedral, 4 → tetrahedral) |
| `fieldStrength` | Spectrochemical-series rank of a ligand | — | ≥ 7.0 (`STRONG_FIELD_THRESHOLD`, NH3) counts as strong field |
| `denticity` | Binding sites per ligand | — | `en` and `C2O4^2-` are bidentate |
| `unpairedElectrons` | Number of unpaired d electrons | — | Drives the magnetic moment |
| `magneticMomentBM` | Spin-only moment $\sqrt{n(n+2)}$ | Bohr magnetons (BM) | |

## Examples

### Primary Usage

```python
from chemscripts.CoordinationComplex import analyzeComplex

# [Fe(CN)6]^4-: strong-field ligand, Fe(II) -> low-spin d6, diamagnetic
analysis = analyzeComplex("Fe", [("CN-", 6)], charge=-4)

print(analysis.spinState)          # low-spin
print(analysis.occupationSummary())  # t2g^6 eg^0
print(analysis.unpairedElectrons)  # 0
print(analysis.magneticMomentBM)   # 0.0
print(analysis)                    # full report with the ASCII diagram
```

The rendered diagram carries its own title line, so printing
`analysis.diagram` alone is self-describing:

```text
[Fe(CN-)6]^4- (low-spin, octahedral, d6)

  eg      ┌───────┐   ┌───────┐
          │       │   │       │
          └───────┘   └───────┘
              dz2        dx2-y2
──────────────────────────────────────────────  Δo
 t2g┌───────┐   ┌───────┐   ┌───────┐
    │   ↑↓  │   │   ↑↓  │   │   ↑↓  │
    └───────┘   └───────┘   └───────┘
        dxy         dxz         dyz
```

### Additional Usage & Edge Cases

High-spin counterexample — the same metal with a weak-field ligand:

```python
from chemscripts.CoordinationComplex import analyzeComplex

# [Fe(H2O)6]^2+: weak field, high-spin d6, 4 unpaired, mu = 4.90 BM
analysis = analyzeComplex("Fe", [("H2O", 6)], charge=2)
print(analysis.spinState, analysis.unpairedElectrons)  # high-spin 4
```

Bidentate ligands count twice toward the coordination number, and the
geometry is inferred automatically:

```python
from chemscripts.CoordinationComplex import analyzeComplex

# [Co(en)3]^3+: 3 bidentate en -> coordination number 6 -> octahedral
analysis = analyzeComplex("Co", [("en", 3)], charge=3)
print(analysis.geometry, analysis.spinState)  # octahedral low-spin
```

Tetrahedral complexes are always high-spin; square planar must be requested
explicitly:

```python
from chemscripts.CoordinationComplex import analyzeComplex

# [NiCl4]^2-: tetrahedral d8, 2 unpaired (paramagnetic)
print(analyzeComplex("Ni", [("Cl-", 4)], charge=-2).unpairedElectrons)  # 2

# [Ni(CN)4]^2-: square planar d8, all paired (diamagnetic)
print(analyzeComplex("Ni", [("CN-", 4)], charge=-2,
                     geometry="squarePlanar").unpairedElectrons)  # 0
```

Custom ligands and metals can be registered for the session:

```python
from chemscripts.CoordinationComplex import analyzeComplex, createCustomLigand

createCustomLigand("myLigand", fieldStrength=9.0, denticity=1, charge=-1)
analysis = analyzeComplex("Fe", [("myLigand", 6)], charge=-3)
print(analysis.spinState)  # low-spin (rank 9.0 is above the NH3 threshold)
```

Invalid input fails hard with a descriptive error:

```python
from chemscripts.CoordinationComplex import analyzeComplex

# Raises ValueError: charge -4 with 6 CN- gives Fe(+2), not +3
analyzeComplex("Fe", [("CN-", 6)], charge=-4, oxidationState=3)

# Raises ValueError: six ligands cannot be tetrahedral
analyzeComplex("Fe", [("H2O", 6)], charge=2, geometry="tetrahedral")
```

The full spectrochemical series (weak → strong) is available for reference:

```python
from chemscripts.CoordinationComplex import spectrochemicalSeries

print(spectrochemicalSeries())
# ['I-', 'Br-', 'Cl-', 'F-', 'OH-', 'H2O', 'NCS-', 'C2O4^2-', 'py',
#  'NH3', 'en', 'bipy', 'phen', 'NO2-', 'PPh3', 'CN-', 'CO']
```

## Limitations & Assumptions

* The d-electron count is computed as periodic-table group − oxidation
  state, valid for d-block metals in `TransitionMetals.json` (groups 3–12,
  periods 4–6).
* Only the ligand set's **strongest** member decides strong vs. weak field
  for mixed-ligand complexes; borderline ligands (notably NH3) can behave
  either way in real complexes.
* No numeric $\Delta$ or pairing-energy values are used; the spin decision
  is the qualitative spectrochemical-series rule, not a calculation.
* Geometries are limited to octahedral, tetrahedral and square planar;
  coordination numbers other than 4 and 6 raise an error unless a geometry
  is passed (and must then match).
* Square-planar filling assumes the large-splitting limit for **all** d
  counts; only d8 square-planar complexes are common in practice.
* The magnetic moment is spin-only; orbital contributions (important for
  some Co(II)/Fe(II) complexes) are ignored.
