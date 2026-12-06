---
title: Combined Gas Law
description: Solves (P1·V1)/T1 = (P2·V2)/T2 for the one missing state variable of a fixed gas sample.
---

# Combined Gas Law

## Overview

`GasLaws.combinedGasLaw` relates the pressure, volume, and temperature of a
fixed amount of gas before and after a change of state:

$$
\frac{P_1 V_1}{T_1} = \frac{P_2 V_2}{T_2}
$$

The amount of gas is assumed constant, and behavior is assumed ideal.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `initialPressureAtm` | Pressure before the change | atm | One of the six arguments must be `None` |
| `initialVolumeLiters` | Volume before the change | L | Each given value must be strictly positive |
| `initialTemperatureK` | Temperature before the change | K | Must be > 0 K |
| `finalPressureAtm` | Pressure after the change | atm | Required unless it is the unknown |
| `finalVolumeLiters` | Volume after the change | L | Required unless it is the unknown |
| `finalTemperatureK` | Temperature after the change | K | Required unless it is the unknown |

## Examples

### Primary Usage

```python
from chemscripts.GasLaws import combinedGasLaw

# A gas at 1.0 atm, 3.0 L, 300 K is compressed to 1.5 L at 350 K; find P2
finalPressureAtm = combinedGasLaw(
    initialPressureAtm=1.0,
    initialVolumeLiters=3.0,
    initialTemperatureK=300.0,
    finalVolumeLiters=1.5,
    finalTemperatureK=350.0,
)
# 2.333... atm
```

### Additional Usage & Edge Cases

```python
# Work backwards: solve for the initial temperature
initialTemperatureK = combinedGasLaw(
    initialPressureAtm=1.0,
    initialVolumeLiters=3.0,
    finalPressureAtm=7.0 / 3.0,
    finalVolumeLiters=1.5,
    finalTemperatureK=350.0,
)

# Both partners of a pair are required unless one is the unknown
combinedGasLaw(
    initialPressureAtm=1.0,
    initialVolumeLiters=3.0,
    finalVolumeLiters=1.5,
    finalTemperatureK=350.0,
)  # ValueError: initialTemperatureK is None and the unknown is 'finalPressureAtm'
```

## Limitations & Assumptions

* Constant amount of gas — moles never appear; if the amount changes, use
  `solveIdealGas` on each state instead.
* Ideal behavior only.
* Each initial/final pair must have a partner value given unless that pair
  member is the unknown being solved for.
* Temperatures must be strictly above 0 K and in kelvin.
