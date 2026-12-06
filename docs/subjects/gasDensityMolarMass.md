---
title: Gas Density and Molar Mass
description: Converts between gas density and molar mass via the ideal gas law (d = MP/RT).
---

# Gas Density and Molar Mass

## Overview

Combining the ideal gas law with the definition of density gives a direct
relationship between a gas's density and its molar mass:

$$
d = \frac{M P}{R T} \quad \Longleftrightarrow \quad M = \frac{d R T}{P}
$$

`GasLaws.molarMassFromDensity` identifies an unknown gas from a measured
density; `GasLaws.densityFromMolarMass` predicts the density of a known gas.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `densityGramsPerLiter` | Gas density $d$ | g/L | Strictly positive |
| `molarMassGramsPerMole` | Molar mass $M$ | g/mol | Strictly positive |
| `pressureAtm` | Pressure $P$ | atm | Strictly positive |
| `temperatureK` | Temperature $T$ | K | Must be > 0 K |

## Examples

### Primary Usage

```python
from chemscripts.GasLaws import molarMassFromDensity, densityFromMolarMass

# A gas has d = 1.96 g/L at 1.00 atm and 273.15 K; identify M
molarMassGramsPerMole = molarMassFromDensity(
    densityGramsPerLiter=1.96,
    pressureAtm=1.00,
    temperatureK=273.15,
)
# 43.86... g/mol -> CO2 (44.01 g/mol)

# Predict the density of N2 at STP
densityGramsPerLiter = densityFromMolarMass(
    molarMassGramsPerMole=28.02,
    pressureAtm=1.0,
    temperatureK=273.15,
)
# 1.2497... g/L
```

### Additional Usage & Edge Cases

```python
# Round trip: density -> molar mass -> density reproduces the input
densityGramsPerLiter = 1.96
molarMassGramsPerMole = molarMassFromDensity(densityGramsPerLiter, 1.0, 273.15)
densityGramsPerLiter = densityFromMolarMass(molarMassGramsPerMole, 1.0, 273.15)
# 1.96 g/L

# Non-positive inputs fail hard
molarMassFromDensity(0.0, 1.0, 273.15)        # ValueError
molarMassFromDensity(1.96, -1.0, 273.15)      # ValueError
molarMassFromDensity(1.96, 1.0, 273.15 - 1)   # ValueError (T must be > 0 K)
```

## Limitations & Assumptions

* Ideal behavior only; real-gas density deviates near condensation.
* Density is mass per unit container volume at the stated $T$ and $P$.
* Temperatures must be strictly above 0 K and in kelvin.
