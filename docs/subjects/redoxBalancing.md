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
When a skeleton has no unique balance at all, `redoxBalanceVerdict` /
`isBalancedRedox` can still check any proposed, fully-coefficiented equation
against it.

## Variables & Units

| Symbol / Parameter | Meaning | Unit | Notes |
| :--- | :--- | :--- | :--- |
| `reactant`, `product` | Half-reaction species | text strings | e.g. `"MnO4^-"`, `"Fe^2+"` |
| `equation` | Skeleton equation | text string | e.g. `"MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+"` |
| `equation` (verdict) | Proposed balance with explicit integer coefficients | text string | e.g. `"2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 5O2 + 8H2O"`; a missing coefficient means 1 |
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

### Checking a proposed balance (`redoxBalanceVerdict` / `isBalancedRedox`)

Some skeletons — permanganate plus peroxide is the classic case — have
**infinitely many** atom- and charge-balanced solutions, because one of the
species can additionally react on its own. For the skeleton
$\text{MnO}_4^- + \text{H}_2\text{O}_2 + \text{H}^+ \rightarrow \text{Mn}^{2+} + \text{O}_2 + \text{H}_2\text{O}$
every equation

$$\underbrace{2\,\text{MnO}_4^- + 5\,\text{H}_2\text{O}_2 + 6\,\text{H}^+ \rightarrow 2\,\text{Mn}^{2+} + 5\,\text{O}_2 + 8\,\text{H}_2\text{O}}_{\text{true redox}} \;+\; n \cdot \underbrace{(2\,\text{H}_2\text{O}_2 \rightarrow \text{O}_2 + 2\,\text{H}_2\text{O})}_{\text{peroxide decomposition}}$$

balances, so the linear system cannot single out the chemically intended
answer and `balanceSkeletonEquation` refuses (see the error message). What you
can still do is **check a proposed balance yourself**:

```python
from chemscripts.Redox import isBalancedRedox, redoxBalanceVerdict

redoxBalanceVerdict("2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 5O2 + 8H2O")
# 'possible solution'  -- balances, but the species set admits others

isBalancedRedox("2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 5O2 + 8H2O")
# True

redoxBalanceVerdict("2H^+ + 2MnO4^- + H2O2 -> 2Mn^2+ + 3O2 + 5H2O")
# 'not a solution'     -- H, O and charge all fail

redoxBalanceVerdict("MnO4^- + 5Fe^2+ + 8H^+ -> Mn^2+ + 5Fe^3+ + 4H2O")
# 'only solution'      -- balanced, lowest terms, unique balance
```

The three verdicts:

| Verdict | Meaning |
| :--- | :--- |
| `"not a solution"` | Well-formed, but atoms and/or charge do not balance. |
| `"possible solution"` | Balances, but is not *the* unique lowest-terms balance of the species as written: either the species set admits several independent balances (ambiguous skeleton), or the coefficients share a common factor $> 1$. |
| `"only solution"` | Balances, coefficients in lowest terms, and the species set as written admits exactly one balance (up to scaling) — `balanceSkeletonEquation` on the same equation would return exactly this. |

`isBalancedRedox(equation)` is the boolean convenience wrapper: `True` exactly
when the verdict is not `"not a solution"`. Structural problems (missing
arrow, coefficient 0, duplicated species, free electrons) raise a descriptive
`RedoxBalanceError` rather than returning a verdict.

## Limitations & Assumptions

* Inputs must be molecular species with explicit charges in the notation
  above; hydrated salts (`CuSO4·5H2O`) and state suffixes (`(aq)`) are not
  parsed.
* `balanceSkeletonEquation` refuses systems with more than one independent
  balance (e.g. two independent redox couples in one skeleton, or a species
  such as $\text{H}_2\text{O}_2$ that can also disproportionate on its own) —
  split them and use the half-reaction API instead, or check a proposed
  balance with `redoxBalanceVerdict`.
* A species that ends up with coefficient 0, or that must move to the other
  side of the arrow, raises a descriptive `RedoxBalanceError` rather than
  being silently rearranged.
* `electronsTransferred` is only computed by the half-reaction route; the
  skeleton route does not perform oxidation-state analysis.
* Species keys and rendered strings use the canonical caret notation
  (`H^+`, `OH^-`, `e^-`), regardless of how the species was spelled on input.
