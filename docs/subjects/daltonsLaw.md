---
title: Dalton's Law of Partial Pressures
description: Computes total pressure from partial pressures, and partial pressures from mole fractions or mole amounts.
---

# Dalton's Law of Partial Pressures

## Overview

For a mixture of non-reacting ideal gases, each gas exerts a partial pressure
proportional to its mole fraction, and the total pressure is the sum of the
partial pressures:

$$
P_\text{total} = \sum_i P_i, \qquad P_i = x_i P_\text{total} = \frac{n_i R T}{V}
$$

`GasLaws` exposes four helpers covering the common exercise variants.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `partialPressuresAtm` | List of partial pressures | atm | Non-empty; entries ≥ 0 |
| `moleFraction` | Mole fraction $x_i$ | dimensionless | Between 0 and 1 inclusive |
| `totalPressureAtm` | Total pressure of the mixture | atm | Strictly positive |
| `molesOfEachGas` | List of mole amounts $n_i$ | mol | Non-empty; total > 0, entries ≥ 0 |
| `temperatureK` | Mixture temperature | K | Must be > 0 K |
| `volumeLiters` | Shared container volume | L | Strictly positive |

## Functions

- `totalPressureFromPartialPressures(partialPressuresAtm)` → total pressure (atm)
- `partialPressureFromMoleFraction(moleFraction, totalPressureAtm)` → partial pressure (atm)
- `partialPressuresFromMoles(molesOfEachGas, temperatureK, volumeLiters)` → list of partial pressures (atm)
- `moleFractionsFromPartialPressures(partialPressuresAtm)` → list of mole fractions

## Examples

### Primary Usage

```python
from chemscripts.GasLaws import (
    partialPressuresFromMoles,
    moleFractionsFromPartialPressures,
)

# 2.0 mol N2 and 1.0 mol O2 in a 20.0 L vessel at 300 K
partialPressuresAtm = partialPressuresFromMoles(
    molesOfEachGas=[2.0, 1.0],
    temperatureK=300.0,
    volumeLiters=20.0,
)
# [2.4617... atm, 1.2308... atm]

moleFractions = moleFractionsFromPartialPressures(partialPressuresAtm)
# [0.666..., 0.333...]
```

### Additional Usage & Edge Cases

```python
from chemscripts.GasLaws import totalPressureFromPartialPressures, partialPressureFromMoleFraction

totalPressureAtm = totalPressureFromPartialPressures([2.0, 0.75, 0.25])  # 3.0 atm
nitrogenPartialAtm = partialPressureFromMoleFraction(2.0 / 3.0, 3.0)     # 2.0 atm

# A zero partial pressure is allowed (the gas is absent)
totalPressureFromPartialPressures([0.0, 1.2])  # 1.2 atm

# All-zero mixtures raise ValueError
moleFractionsFromPartialPressures([0.0, 0.0])  # ValueError

# Mole fractions outside [0, 1] raise ValueError
partialPressureFromMoleFraction(1.5, 3.0)  # ValueError
```

## Limitations & Assumptions

* Non-reacting gases — the law does not account for chemical reactions
  between mixture components.
* Ideal behavior; the $n_i R T / V$ route assumes each gas alone fills the
  whole container.
* Partial pressures may be zero, but the total must be greater than zero.
