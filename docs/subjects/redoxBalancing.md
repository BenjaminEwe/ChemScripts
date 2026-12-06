---
title: Redox Balancing
description: Balances redox half-reactions and full skeleton equations in acidic or basic solution, using exact integer arithmetic.
---

# Redox Balancing

## Overview

`Redox.py` balances oxidation-reduction reactions. Two routes are provided:

1. **Half-reaction method** (`balanceHalfReaction` + `combineHalfReactions`) —
   the textbook algorithm: balance everything except H and O, balance O with
   $\text{H}_2\text{O}$, balance H with $\text{H}^+$, balance charge with
   electrons, then scale both half-reactions so the electrons cancel.
2. **Skeleton balancing** (`balanceSkeletonEquation`) — the smarter route that
   reaches the same result in one step: it solves the linear system "every
   element balances and the charge balances" exactly (integer nullspace),
   treating $\text{H}_2\text{O}$ and $\text{H}^+$ (acidic) or $\text{H}_2\text{O}$
   and $\text{OH}^-$ (basic) as unknowns that may be needed on either side.

All arithmetic is exact (integers and fractions); no floating point is used in
the balancing itself. Every invalid input fails hard with a descriptive error.

## Variables & Units

| Symbol / Parameter | Meaning | Unit | Notes |
| :--- | :--- | :--- | :--- |
| `reactant`, `product` | Half-reaction species | text strings | e.g. `"MnO4^-"`, `"Fe^2+"` |
| `equation` | Skeleton equation | text string | e.g. `"MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+"` |
| `medium` | Solution medium | `"acidic"` or `"basic"` | Default `"acidic"`; decides whether $\text{H}^+$ or $\text{OH}^-$ is inserted |
| `electronsTransferred` | Electrons moved per equation as written | count (dimensionless) | Set by the half-reaction route; `None` for skeleton balancing |

Species notation: element symbols with optional multipliers and parentheses
(`H2O`, `Ca(OH)2`, `Fe(CN)6^4-`), charges after a `^` (`MnO4^-`, `Fe^2+`,
`Fe^{3+}`) or a bare trailing sign for magnitude 1 (`H+`, `OH-`). The electron
is `e^-`. A digit directly before a bare sign (`Fe2+`) is rejected as
ambiguous — write `Fe^2+`.

## Examples

### Primary Usage — skeleton balancing

```python
from chemscripts.Redox import balanceSkeletonEquation

# Acidic permanganate/iron(II) reaction: H+ and H2O are inserted
# automatically.
equation = balanceSkeletonEquation("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+")
print(equation)
# MnO4^- + 5Fe^2+ + 8H^+ -> Mn^2+ + 5Fe^3+ + 4H2O
print(equation.isAtomBalanced(), equation.isChargeBalanced())  # True True
```

### Half-reaction method (same result, with electron bookkeeping)

```python
from chemscripts.Redox import balanceHalfReaction, combineHalfReactions

reduction = balanceHalfReaction("MnO4^-", "Mn^2+", "acidic")
print(reduction)
# MnO4^- + 8H^+ + 5e^- -> Mn^2+ + 4H2O
print(reduction.electronsTransferred)  # 5

oxidation = balanceHalfReaction("Fe^2+", "Fe^3+", "acidic")
print(oxidation)
# Fe^2+ -> Fe^3+ + e^-

equation = combineHalfReactions(reduction, oxidation)
print(equation)
# MnO4^- + 8H^+ + 5Fe^2+ -> Mn^2+ + 4H2O + 5Fe^3+
print(equation.electronsTransferred)   # 5
```

### Basic medium

For basic solution either pass `medium="basic"` directly or balance acidic and
convert with `toBasic()` (adds $\text{OH}^-$ to both sides, turns
$\text{H}^+$ into $\text{H}_2\text{O}$, cancels duplicate water):

```python
from chemscripts.Redox import balanceSkeletonEquation, balanceHalfReaction

print(balanceSkeletonEquation("MnO4^- + I^- -> MnO2 + IO3^-", "basic"))
# 2MnO4^- + I^- + H2O -> 2MnO2 + IO3^- + 2OH^-

print(balanceHalfReaction("MnO4^-", "Mn^2+", "acidic").toBasic())
# MnO4^- + 5e^- + 4H2O -> Mn^2+ + 8OH^-
```

### Additional edge cases

```python
from chemscripts.Redox import balanceSkeletonEquation

# Combustion-style skeletons may already list H2O (no redox couple needed):
print(balanceSkeletonEquation("C2H6O + O2 -> CO2 + H2O"))
# C2H6O + 3O2 -> 2CO2 + 3H2O

# Simple electron transfer with no H+/H2O at all:
print(balanceSkeletonEquation("Zn + Cu^2+ -> Zn^2+ + Cu"))
# Zn + Cu^2+ -> Zn^2+ + Cu

# Disproportionation in basic solution:
print(balanceSkeletonEquation("Cl2 -> Cl^- + ClO3^-", "basic"))
# 3Cl2 + 6OH^- -> 5Cl^- + ClO3^- + 3H2O
```

Invalid input fails hard:

```python
from chemscripts.ChemFormula import parseFormula
from chemscripts.Redox import balanceSkeletonEquation

balanceSkeletonEquation("H2 + O2 -> H2O + H2O2")
# RedoxBalanceError: ... does not have a unique balance ...

parseFormula("Fe2+")
# FormulaParseError: Ambiguous charge ... use 'Fe^2+' for iron(II).
```

## Limitations & Assumptions

* Inputs must be molecular species with explicit charges in the notation
  above; hydrated salts (`CuSO4·5H2O`) and state suffixes (`(aq)`) are not
  parsed.
* `balanceSkeletonEquation` refuses systems with more than one independent
  balance (e.g. two independent redox couples in one skeleton) — split them
  and use the half-reaction API instead.
* A species that ends up with coefficient 0, or that must move to the other
  side of the arrow, raises a descriptive `RedoxBalanceError` rather than
  being silently rearranged.
* `electronsTransferred` is only computed by the half-reaction route; the
  skeleton route does not perform oxidation-state analysis.
* Species keys and rendered strings use the canonical caret notation
  (`H^+`, `OH^-`, `e^-`), regardless of how the species was spelled on input.
