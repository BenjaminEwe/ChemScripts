---
title: Ideal Gas Law
description: Solves PV = nRT for the one missing quantity among pressure, volume, moles, and temperature.
---

# Ideal Gas Law

## Overview

`GasLaws.solveIdealGas` models the relationship between the pressure, volume,
amount, and temperature of an ideal gas:

$$
P V = n R T
$$

It assumes ideal behavior (negligible molecular volume, no intermolecular
forces), which is accurate for most gases at moderate temperatures and low
pressures.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `pressureAtm` | Pressure of the gas | atm | Exactly one argument must be `None` (the unknown) |
| `volumeLiters` | Volume of the container | L | Must be strictly positive when given |
| `moles` | Amount of gas | mol | Must be strictly positive when given |
| `temperatureK` | Absolute temperature | K | Must be > 0 K; °C is not accepted |
| $R$ | Gas constant | L·atm/(mol·K) | 0.082057, built in |

## Examples

### Primary Usage

```python
from chemscripts.GasLaws import solveIdealGas

# P = nRT / V for 1.0 mol of gas at 273.15 K in 22.4 L
resultingPressureAtm = solveIdealGas(
    volumeLiters=22.4,
    moles=1.0,
    temperatureK=273.15,
)
# 1.0004... atm
```

### Additional Usage & Edge Cases

```python
# Solve for temperature, given P, V, n
temperatureK = solveIdealGas(pressureAtm=1.5, volumeLiters=10.0, moles=0.5)

# Over-determined: raises ValueError (no None argument)
solveIdealGas(pressureAtm=1.0, volumeLiters=22.4, moles=1.0, temperatureK=273.15)

# Under-determined: raises ValueError (two None arguments)
solveIdealGas(pressureAtm=1.0, volumeLiters=22.4)

# Temperatures in °C are rejected with a hint to add 273.15
solveIdealGas(pressureAtm=1.0, volumeLiters=22.4, temperatureC=0)  # TypeError
solveIdealGas(pressureAtm=1.0, volumeLiters=22.4, temperatureK=0)  # ValueError
```

## Limitations & Assumptions

* Ideal behavior only; use `vanDerWaalsPressure` for real gases at high
  pressure or low temperature.
* Exactly one argument must be left as `None` — the solver is not a general
  equation-of-state fitter.
* Temperatures must be strictly above 0 K and in kelvin, never °C.
* All given quantities must be strictly positive and finite.
