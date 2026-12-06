---
title: Van der Waals Equation
description: Computes real-gas pressure from the van der Waals equation, with constants by gas name or custom values.
---

# Van der Waals Equation

## Overview

The van der Waals equation corrects the ideal gas law for molecular
attraction (constant $a$) and finite molecular volume (constant $b$):

$$
\left(P + \frac{a n^2}{V^2}\right)(V - n b) = n R T
\qquad\Longrightarrow\qquad
P = \frac{n R T}{V - n b} - \frac{a n^2}{V^2}
$$

`GasLaws` solves it for pressure, either with explicit constants or with
constants looked up from `VanderwaalsConstants.json` by gas name.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `moles` | Amount of gas $n$ | mol | Strictly positive |
| `volumeLiters` | Container volume $V$ | L | Strictly positive; must exceed $n b$ |
| `temperatureK` | Temperature $T$ | K | Must be > 0 K |
| `aAtmL2PerMol2` | Attraction constant $a$ | atm·L²/mol² | Strictly positive |
| `bLitersPerMol` | Excluded volume constant $b$ | L/mol | Strictly positive |
| `gasName` | Gas name for lookup | text | Case-insensitive, e.g. `"carbon dioxide"` |

## Functions

- `vanDerWaalsPressure(moles, volumeLiters, temperatureK, aAtmL2PerMol2, bLitersPerMol)` → pressure (atm)
- `vanDerWaalsPressureByGasName(gasName, moles, volumeLiters, temperatureK)` → pressure (atm)
- `getVanderwaalsConstants(gasName)` → `{'a': ..., 'b': ...}` from the database
- `createCustomGas(gasName, aAtmL2PerMol2, bLitersPerMol)` → registers a gas for this session

## Examples

### Primary Usage

```python
from chemscripts.GasLaws import vanDerWaalsPressureByGasName

# 1.0 mol of CO2 in a 0.5 L container at 350 K
carbonDioxidePressureAtm = vanDerWaalsPressureByGasName(
    gasName="carbon dioxide",
    moles=1.0,
    volumeLiters=0.5,
    temperatureK=350.0,
)
# ~51.3 atm, versus ~57.4 atm from the ideal gas law
```

### Additional Usage & Edge Cases

```python
from chemscripts.GasLaws import vanDerWaalsPressure, createCustomGas, getVanderwaalsConstants

# Explicit constants instead of a name lookup
pressureAtm = vanDerWaalsPressure(
    moles=1.0,
    volumeLiters=0.5,
    temperatureK=350.0,
    aAtmL2PerMol2=3.592,
    bLitersPerMol=0.04267,
)

# Register a gas that is not in the database (per session)
createCustomGas("chlorine", aAtmL2PerMol2=6.49, bLitersPerMol=0.05622)
chlorineConstants = getVanderwaalsConstants("CHLORINE")  # case-insensitive

# Excluded volume consuming the container: no physical solution
vanDerWaalsPressure(
    moles=10.0, volumeLiters=0.4, temperatureK=300.0,
    aAtmL2PerMol2=3.592, bLitersPerMol=0.04267,
)  # ValueError: n*b = 0.4267 L >= V = 0.4 L

# Unknown gas names list the known gases in the error
vanDerWaalsPressureByGasName("unicorn gas", 1.0, 1.0, 300.0)  # KeyError
```

## Limitations & Assumptions

* Solves for pressure only; solving for $V$ or $T$ given $P$ is not supported.
* Requires $V > n b$ — otherwise there is no physical solution and the call
  raises `ValueError`.
* van der Waals is a *correction*, not exact: accuracy degrades near the
  critical point and at very high densities.
* Database lookups are case-insensitive and match the (lower-cased) names in
  `VanderwaalsConstants.json`.
