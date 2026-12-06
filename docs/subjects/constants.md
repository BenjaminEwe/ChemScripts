---
title: Physical Constants
description: A registry of the physical constants used across the OpenStax Chemistry 2e exercises (gas constants, Avogadro's number, Faraday constant, atomic masses, quantum constants), with importConstants() printing every value and definition.
---

# Physical Constants

## Overview

`Constants.py` is a registry of the constants that recur throughout the
OpenStax Chemistry 2e exercises. Each constant is a plain module-level
value that can be imported directly, and the registry itself
(`Constants.CONSTANTS`) pairs every value with its unit and a
one-line definition. The single function `importConstants()` prints the
full table — name, value, unit, definition — and returns the constants
as a dict, so it doubles as a quick reference and a one-call import.

Values follow the SI definitions where a constant is exact by
definition ($N_A$, $e$, $h$, $k_B$, $c$) and CODATA otherwise. The two
gas constants use the same six-significant-figure values as
`GasLaws.py` ($R = 8.31446\ \text{kPa·L/(mol·K)} = 0.082057\ \text{L·atm/(mol·K)}$).

## Variables & Units

| Constant | Symbol | Meaning | Unit | Notes |
| :--- | :--- | :--- | :--- | :--- |
| `GasConstant_atm` | $R$ | Ideal gas constant for pressure in atm | L·atm/(mol·K) | Use with `solveIdealGas`/`combinedGasLaw` inputs in atm |
| `GasConstant_kPa` | $R$ | Ideal gas constant for pressure in kPa | kPa·L/(mol·K) | Numerically equal to J/(mol·K) since 1 kPa·L = 1 J |
| `MolarVolumeSTP` | — | Molar volume of an ideal gas at STP | L/mol | At 273.15 K and 1 atm; equals $R_{atm} \cdot 273.15$ |
| `KelvinOffset` | — | Celsius-to-kelvin offset | K | $T(\text{K}) = T(°\text{C}) + 273.15$ |
| `AvogadroNumber` | $N_A$ | Particles per mole | mol⁻¹ | Exact by SI definition |
| `FaradayConstant` | $F$ | Charge of one mole of electrons | C/mol e⁻ | $F = N_A e$ |
| `ElementaryCharge` | $e$ | Charge of a single proton | C | Exact by SI definition; electron carries $-e$ |
| `ElectronMass` | $m_e$ | Rest mass of an electron | kg | |
| `ProtonMass` | $m_p$ | Rest mass of a proton | kg | |
| `NeutronMass` | $m_n$ | Rest mass of a neutron | kg | |
| `PlanckConstant` | $h$ | Photon energy per frequency, $E = h\nu$ | J·s | Exact by SI definition |
| `SpeedOfLight` | $c$ | Speed of light in vacuum | m/s | Exact by SI definition |
| `BoltzmannConstant` | $k_B$ | Gas constant per particle, $R/N_A$ | J/K | Exact by SI definition |
| `RydbergEnergy` | $R_y$ | Ground-state hydrogen energy magnitude (Bohr model) | J | $R_y = h c R_H$ |
| `BohrRadius` | $a_0$ | Electron–nucleus distance in ground-state Bohr hydrogen | m | |

## Examples

### Primary usage

```python
from chemscripts import importConstants

consts = importConstants()          # prints every constant with its definition
# GasConstant_atm = 0.082057 L*atm/(mol*K)
#     Ideal gas constant R for pressure in atm and volume in liters.
# GasConstant_kPa = 8.31446 kPa*L/(mol*K)
#     Ideal gas constant R for pressure in kPa and volume in liters ...
# ...

faradays = consts["FaradayConstant"]
# 96485.33212
```

### Direct import of individual constants

```python
from chemscripts import AvogadroNumber, PlanckConstant, SpeedOfLight

# Energy of a photon with wavelength 500 nm:
energyJ = PlanckConstant * SpeedOfLight / 500e-9
# 3.972e-19

# Molecules in 0.250 mol of gas:
molecules = 0.250 * AvogadroNumber
# 1.5055e23
```

### Converting between scales and units

```python
from chemscripts import KelvinOffset, GasConstant_kPa, GasConstant_atm

# 25 °C in kelvin:
25.0 + KelvinOffset
# 298.15

# The two gas constants describe the same R:
GasConstant_kPa / GasConstant_atm
# 101.33...  (1 atm ≈ 101.325 kPa)
```

## Limitations & Assumptions

* Constants are fixed values, not conversions between arbitrary units:
  besides `KelvinOffset`, the only unit bridging is the identity
  1 kPa·L = 1 J built into `GasConstant_kPa`.
* The gas constants carry the same six-significant-figure rounding as
  `GasLaws.py`; the exact SI constants ($N_A$, $e$, $h$, $k_B$, $c$) are
  represented exactly. Derived checks (e.g. $F = N_A e$) therefore
  agree only to the rounding of the rounded inputs.
* `MolarVolumeSTP` assumes ideal-gas behaviour at 273.15 K and 1 atm;
  real gases deviate slightly (see the Van der Waals page for
  non-ideal work).
* Atomic masses of elements and compounds are *not* here — they live in
  `MolarMass.py`'s `AtomicMasses.json` database.
