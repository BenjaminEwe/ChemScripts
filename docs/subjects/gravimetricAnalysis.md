---
title: Gravimetric Analysis
description: Computes the mass percentage of an analyte in a sample from the mass of an insoluble precipitate formed with an excess reagent.
---

# Gravimetric Analysis

## Overview

Gravimetric analysis determines how much of a target species (the **analyte**) a sample contains by converting all of it into an insoluble solid (the **precipitate**) and weighing that solid.  With the precipitating reagent in **excess**, the analyte is fully consumed, so:

$$n_{\text{analyte}} = n_{\text{precipitate}} \cdot \frac{\nu_{\text{analyte}}}{\nu_{\text{precipitate}}}, \qquad m_{\text{analyte}} = n_{\text{analyte}} \cdot M_{\text{analyte}}, \qquad w\% = 100 \cdot \frac{m_{\text{analyte}}}{m_{\text{sample}}}$$

where $n_{\text{precipitate}} = m_{\text{precipitate}} / M_{\text{precipitate}}$.  `Stoichiometry.gravimetricAnalysis` implements this chain using the molar-mass machinery of `MolarMass.py`.

!!! note "Key restriction"
    The function assumes the precipitate is **fully insoluble** (Ksp effectively zero) and the reagent is in **excess**, so every mole of analyte ends up in the weighed solid.  For real, sparingly soluble salts the reported percentage is a lower bound.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `sampleMass` | Mass of the original sample | g | Strictly positive |
| `precipitateMass` | Mass of the dried precipitate | g | Strictly positive |
| `analyteFormula` | Formula of the quantified species, e.g. `"MgSO4"` | - | Hydrates accepted (`"MgSO4·7H2O"`) |
| `precipitateFormula` | Formula of the pure dried precipitate, e.g. `"BaSO4"` | - | Must be the anhydrous weighed form |
| `molesAnalytePerMolePrecipitate` | Moles of analyte per mole of precipitate | mol/mol | Default `1.0`; `1/3` for $\mathrm{Al_2(SO_4)_3 \to 3\,BaSO_4}$ |
| `atomicMasses` | Optional isotope mass overrides | g/mol | Forwarded to `MolarMass.molarMass` |
| `massPercent` (result) | Mass percentage of the analyte in the sample | % | 0–100 scale |
| `analyteMassGrams` (result) | Mass of the sample that is actually analyte | g | |
| `report` (result) | Human-readable three-line summary | - | Print it for a textbook-style answer |

## Examples

### Primary Usage

The classic sulfate determination: a 0.45 g sample containing some $\mathrm{MgSO_4}$ is dissolved in water with excess $\mathrm{Ba(NO_3)_2}$; 0.6 g of $\mathrm{BaSO_4}$ precipitates.

```python
from chemscripts.Stoichiometry import gravimetricAnalysis

result = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")
print(result["report"])
```

Output:

```text
Sample weight: 0.45 g
Percent of sample that is MgSO4: 68.76%
Weight of the sample that is actually MgSO4: 0.309434 g
```

### Additional Usage & Edge Cases

Non-unity stoichiometry — all sulfate of $\mathrm{Al_2(SO_4)_3}$ precipitated as $\mathrm{BaSO_4}$ gives 3 mol precipitate per mol analyte:

```python
result = gravimetricAnalysis(
    1.2, 1.05022, "Al2(SO4)3", "BaSO4",
    molesAnalytePerMolePrecipitate=1.0 / 3.0,
)
print(result["massPercent"])   # 42.77 — mass % of Al2(SO4)3 in the sample
```

A hydrated analyte is handled by passing the hydrate formula:

```python
result = gravimetricAnalysis(0.6, 0.4, "MgSO4·7H2O", "BaSO4")
```

Invalid input fails hard with a descriptive message, including the physically impossible case where the precipitate implies more analyte than the whole sample:

```python
gravimetricAnalysis(0.45, 5.0, "MgSO4", "BaSO4")
# ValueError: Inconsistent input: the precipitate implies 3.43868 g of
# MgSO4, which is more than the whole sample (0.45 g). ...
```

## Limitations & Assumptions

* The precipitate must be **fully insoluble** (Ksp effectively 0) and the reagent in **excess**; otherwise the result underestimates the analyte.  This restriction is stated in the function description.
* The weighed solid is assumed to be the pure, anhydrous compound given by `precipitateFormula` (no occluded impurities, no residual water).
* Only masses and molar masses enter the calculation; the excess reagent amount is irrelevant because the analyte is limiting.
* A computed analyte mass larger than the sample mass raises a `ValueError` — this signals inconsistent inputs (wrong formula, wrong stoichiometric ratio, or a bad precipitate mass).
