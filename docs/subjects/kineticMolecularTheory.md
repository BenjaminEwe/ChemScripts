---
title: Kinetic Molecular Theory
description: Computes root-mean-square molecular speeds and Graham's law effusion-rate ratios.
---

# Kinetic Molecular Theory

## Overview

Kinetic molecular theory connects a gas's temperature to the average speed of
its molecules. The root-mean-square speed is

$$
v_\text{rms} = \sqrt{\frac{3RT}{M}}
$$

and Graham's law states that effusion rate is inversely proportional to the
square root of molar mass:

$$
\frac{\text{rate}_1}{\text{rate}_2} = \sqrt{\frac{M_2}{M_1}}
$$

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `molarMassGramsPerMole` | Molar mass $M$ | g/mol | Strictly positive; converted to kg/mol internally for `rmsSpeed` |
| `temperatureK` | Temperature $T$ | K | Must be > 0 K |
| `molarMassOfGas1` / `molarMassOfGas2` | Molar masses compared in Graham's law | g/mol | Strictly positive |
| $R$ | Gas constant | J/(mol·K) | 8.31446, built in |

## Functions

- `rmsSpeed(molarMassGramsPerMole, temperatureK)` → root-mean-square speed (m/s)
- `effusionRateRatio(molarMassOfGas1, molarMassOfGas2)` → rate₁/rate₂ (dimensionless)

## Examples

### Primary Usage

```python
from chemscripts.GasLaws import rmsSpeed, effusionRateRatio

# v_rms of O2 (32.00 g/mol) at 300 K
oxygenRmsSpeed = rmsSpeed(molarMassGramsPerMole=32.00, temperatureK=300.0)
# 482.06... m/s

# How many times faster does H2 (2.016 g/mol) effuse than O2?
hydrogenEffusionRatio = effusionRateRatio(
    molarMassOfGas1=2.016,   # gas 1
    molarMassOfGas2=32.00,   # gas 2
)
# 3.98... -> H2 effuses ~4x faster
```

### Additional Usage & Edge Cases

```python
# Effusion ratio at constant temperature is temperature-independent
effusionRateRatio(2.016, 32.00)  # same value at any temperature

# v_rms rises with the square root of temperature
rmsSpeed(32.00, 600.0)  # ~1.414x the value at 300 K

# Invalid inputs fail hard
rmsSpeed(0, 300.0)      # ValueError
rmsSpeed(32.00, 0.0)    # ValueError (T must be > 0 K)
effusionRateRatio(-4.0, 32.00)  # ValueError
```

## Limitations & Assumptions

* `rmsSpeed` is for a single gas species; mixtures need per-component calls.
* Effusion (through a pinhole into vacuum), not diffusion — Graham's law is
  only approximately valid for diffusion.
* The distribution is Maxwell-Boltzmann; $v_\text{rms}$ is not the average or
  most-probable speed ($\bar{v} = \sqrt{8RT/\pi M}$, $v_p = \sqrt{2RT/M}$).
