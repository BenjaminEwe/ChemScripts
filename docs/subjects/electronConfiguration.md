---
title: Electron Configuration
description: Ground-state electron configuration of any neutral atom (H to Og), filled by the Aufbau principle with the known transition-metal and inner-transition-metal exceptions applied.
---

# Electron Configuration

## Overview

`electronConfiguration` builds the ground-state electron configuration of a neutral atom, either from its element symbol or its atomic number. Electrons are placed into subshells following the Aufbau (Madelung) filling order

$$1s \to 2s \to 2p \to 3s \to 3p \to 4s \to 3d \to 4p \to 5s \to 4d \to 5p \to 6s \to 4f \to 5d \to 6p \to 7s \to 5f \to 6d \to 7p$$

with each subshell holding at most $2(2\ell + 1)$ electrons. The experimentally observed ground-state exceptions to this order (Cr, Cu, Nb, Mo, Ru, Rh, Pd, Ag, La, Ce, Gd, Pt, Au, Ac, Th, Pa, U, Np, Cm, Lr) are applied on top, so the module returns the real configuration rather than the naive Aufbau prediction.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `element` | The atom to configure | — | Element symbol (`"Fe"`, case-sensitive) or atomic number `int` (`26`) |
| return value | Configuration string | — | Terms like `1s^2`, joined by single spaces, in filling order |

## Examples

### Primary Usage

```python
from chemscripts import electronConfiguration

neonConfiguration = electronConfiguration("Ne")
print(neonConfiguration)   # 1s^2 2s^2 2p^6

ironConfiguration = electronConfiguration(26)
print(ironConfiguration)   # 1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^6
```

### Additional Usage & Edge Cases

Exception elements get their real ground state, with the promoted electron placed correctly and emptied subshells omitted:

```python
from chemscripts import electronConfiguration

print(electronConfiguration("Cr"))   # 1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^5
print(electronConfiguration("Cu"))   # 1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^10
print(electronConfiguration("Pd"))   # ... 4p^6 4d^10        (no 5s term: 5s^0)
```

Invalid input fails hard with `ElectronConfigError`:

```python
from chemscripts import ElectronConfigError, electronConfiguration

try:
    electronConfiguration("fe")       # element symbols are case-sensitive
except ElectronConfigError as exc:
    print(exc)                        # ... Element symbols are case-sensitive: 'Fe'.

try:
    electronConfiguration(119)
except ElectronConfigError as exc:
    print(exc)                        # Atomic number must be between 1 and 118, got 119.
```

## Limitations & Assumptions

* Only **neutral atoms** are supported; ions (e.g. Fe^3+) are a planned extension.
* Configurations are written in **filling order** (`4s` before `3d`), the convention used when writing full configurations by hand — not in order of increasing $n$.
* The exception table lists the experimentally observed ground states (NIST). A few very heavy elements (around Lr and beyond) have configurations that are still experimentally uncertain; the module returns the commonly accepted assignment.
* The result is a plain string in caret notation (`1s^2`); superscript Unicode formatting is not applied.
