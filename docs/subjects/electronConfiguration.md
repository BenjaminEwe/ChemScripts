---
title: Electron Configuration
description: Ground-state electron configuration of any neutral atom (H to Og), filled by the Aufbau principle with the known transition-metal and inner-transition-metal exceptions applied.
---

# Electron Configuration

## Overview

`electronConfiguration` builds the ground-state electron configuration of a neutral atom or a simple ion, either from its element symbol, its atomic number, or an ion string in the package's charge notation. Electrons are placed into subshells following the Aufbau (Madelung) filling order

$$1s \to 2s \to 2p \to 3s \to 3p \to 4s \to 3d \to 4p \to 5s \to 4d \to 5p \to 6s \to 4f \to 5d \to 6p \to 7s \to 5f \to 6d \to 7p$$

with each subshell holding at most $2(2\ell + 1)$ electrons. The experimentally observed ground-state exceptions to this order (Cr, Cu, Nb, Mo, Ru, Rh, Pd, Ag, La, Ce, Gd, Pt, Au, Ac, Th, Pa, U, Np, Cm, Lr) are applied on top, so the module returns the real configuration rather than the naive Aufbau prediction.

Ions are built from the neutral atom's configuration, as in the textbook treatment: **cations** lose electrons from the outside in, one period group ($ns$, $(n-2)f$, $(n-1)d$, $np$) at a time — so $ns$ empties before $(n-1)d$ for transition metals — and **anions** gain electrons in Aufbau order into the first subshells with free capacity.

## Variables & Units

| Symbol / Parameter | Meaning | SI / Metric Unit | Notes |
| :--- | :--- | :--- | :--- |
| `element` | The species to configure | — | Atomic number `int` (neutral), element symbol (`"Fe"`, case-sensitive), or ion string (`"Fe^2+"`, `"Fe^{3+}"`, `"Cl-"`) |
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

Ions: cations lose $ns$ electrons before $(n-1)d$; anions fill to the next noble-gas configuration:

```python
from chemscripts import electronConfiguration

print(electronConfiguration("Fe^3+"))   # 1s^2 2s^2 2p^6 3s^2 3p^6 3d^5
print(electronConfiguration("Fe^{3+}")) # braced charge notation: same result
print(electronConfiguration("Pb^2+"))   # 6p^2 gone, the 6s^2 lone pair stays
print(electronConfiguration("Cl-"))     # 1s^2 2s^2 2p^6 3s^2 3p^6  (= argon)
print(electronConfiguration("O^2-"))    # 1s^2 2s^2 2p^6               (= neon)
```

Exception elements keep their real ground state, with the promoted electron placed correctly and emptied subshells omitted:

```python
from chemscripts import electronConfiguration

print(electronConfiguration("Cr"))   # 1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^5
print(electronConfiguration("Pd"))   # ... 4p^6 4d^10        (no 5s term: 5s^0)
```

Invalid input fails hard with `ElectronConfigError`:

```python
from chemscripts import ElectronConfigError, electronConfiguration

for badSpecies in ("fe", 119, "H^2+", "H2O"):
    try:
        electronConfiguration(badSpecies)
    except ElectronConfigError as exc:
        print(f"{badSpecies!r}: {exc}")
```

## Limitations & Assumptions

* Ion configurations follow the textbook model (remove/add electrons from the neutral ground state); they are not spectroscopically measured term-resolved configurations.
* Configurations are written in **filling order** (`4s` before `3d`), the convention used when writing full configurations by hand — not in order of increasing $n$.
* The exception table lists the experimentally observed neutral ground states (NIST). A few very heavy elements (around Lr and beyond) have configurations that are still experimentally uncertain; the module returns the commonly accepted assignment.
* The result is a plain string in caret notation (`1s^2`); superscript Unicode formatting is not applied. A bare nucleus with no electrons (`H^+`) yields an empty string.
