"""
Redox.py — balance REDOX reactions (OpenStax Chemistry 2e, Chapters 4 & 17).

Provides:

- ``balanceHalfReaction``     balance a single half-reaction with the
                              textbook algorithm: balance everything except
                              H and O, balance O with H2O, balance H with
                              H+, balance charge with electrons.
- ``combineHalfReactions``    scale two half-reactions so the electrons
                              cancel and sum them into one balanced equation.
- ``balanceSkeletonEquation`` balance a whole skeleton equation directly
                              (the "smarter way"): solve the atom + charge
                              linear system exactly, treating H2O and H+
                              (acidic) or H2O and OH- (basic) as unknowns.
                              Produces exactly the same result as the
                              half-reaction method for any redox equation
                              with a unique balance.
- ``redoxBalanceVerdict``     classify a proposed fully-coefficiented
                              equation as "not a solution" / "possible
                              solution" / "only solution" — useful for
                              skeletons whose species set admits several
                              independent balances.
- ``isBalancedRedox``         True when a proposed equation balances
                              (atoms and charge) at all.

All arithmetic is exact (integers / Fractions); there is no floating point
anywhere near the balancing itself.  Everything fails hard with a
descriptive error on invalid input (guideline 1).

Notation for species:
- Element symbols with optional multipliers and parentheses, e.g.
  ``H2O``, ``Fe``, ``Cr2O7``, ``Ca(OH)2``, ``Fe(CN)6``.
- Charges are written after a ``^``: ``MnO4^-``, ``Fe^2+``, ``Fe^{3+}``,
  ``SO4^2-``.  A bare trailing sign directly after an element or closing
  parenthesis also means a magnitude-1 charge: ``H+``, ``OH-``, ``Fe3+``
  is NOT accepted (ambiguous) — write ``Fe^3+``.
- The electron is written ``e^-`` (or ``e-``).

Species strings are parsed with the shared parser in ``ChemFormula.py``;
see that module for the full notation reference.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd
from typing import Literal

from .ChemFormula import FormulaInfo, FormulaParseError, parseFormula

MEDIUMS = ("acidic", "basic")

# The only species users must never list in a skeleton equation: free
# electrons.  H2O / H+ / OH- may be listed (e.g. combustion skeletons or
# equations that already show H+); they are then balanced as regular
# species, and only the reserved species not present are auto-inserted.
_ELECTRON_SPECIES = {"e-", "e^-"}


# =============================================================
# Errors
# =============================================================

class RedoxBalanceError(ValueError):
    """Raised when a redox equation or half-reaction cannot be balanced."""


# =============================================================
# Small exact-arithmetic helpers
# =============================================================

def _lcm(a: int, b: int) -> int:
    return a // gcd(a, b) * b


def _integerize(vector: list[Fraction]) -> list[int]:
    """Scale a rational vector to the smallest integer vector (gcd = 1)."""

    denominators = [f.denominator for f in vector]
    common = 1
    for d in denominators:
        common = _lcm(common, d)

    ints = [int(f * common) for f in vector]

    g = 0
    for v in ints:
        g = gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]

    return ints


def _nullspace(matrix: list[list[Fraction]]) -> list[list[Fraction]]:
    """Return a basis of the nullspace of a rational matrix."""

    if not matrix:
        return []

    rows = [row[:] for row in matrix]
    nRows = len(rows)
    nCols = len(rows[0])

    pivotCols: list[int] = []
    r = 0
    for c in range(nCols):
        pivot = next((i for i in range(r, nRows) if rows[i][c] != 0), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(nRows):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [a - factor * b for a, b in zip(rows[i], rows[r])]
        pivotCols.append(c)
        r += 1
        if r == nRows:
            break

    freeCols = [c for c in range(nCols) if c not in pivotCols]

    basis: list[list[Fraction]] = []
    for fc in freeCols:
        vec = [Fraction(0)] * nCols
        vec[fc] = Fraction(1)
        for i, pc in enumerate(pivotCols):
            vec[pc] = -rows[i][fc]
        basis.append(vec)

    return basis


# =============================================================
# Equation data structures
# =============================================================

def _renderSide(side: dict[str, int]) -> str:
    parts = []
    for species, coeff in side.items():
        parts.append(species if coeff == 1 else f"{coeff}{species}")
    return " + ".join(parts)


def _addInto(target: dict[str, int], source: dict[str, int]) -> None:
    for species, coeff in source.items():
        target[species] = target.get(species, 0) + coeff
        if target[species] == 0:
            del target[species]


def _cancelAcross(left: dict[str, int], right: dict[str, int]) -> None:
    """Remove species that appear on both sides (min of the two amounts)."""

    for species in list(left.keys()):
        if species in right:
            common = min(left[species], right[species])
            left[species] -= common
            right[species] -= common
            if left[species] == 0:
                del left[species]
            if right[species] == 0:
                del right[species]


def _gcdOfAll(counts: dict[str, int]) -> int:
    g = 0
    for v in counts.values():
        g = gcd(g, abs(v))
    return g


def _sideAtoms(side: dict[str, int]) -> dict[str, int]:
    totals: dict[str, int] = {}
    for species, coeff in side.items():
        info = parseFormula(species)
        for el, count in info.elements.items():
            totals[el] = totals.get(el, 0) + coeff * count
    return totals


def _sideCharge(side: dict[str, int]) -> int:
    return sum(coeff * parseFormula(species).charge for species, coeff in side.items())


def _checkBalanced(
    left: dict[str, int],
    right: dict[str, int],
    context: str,
) -> None:
    """Fail hard if the two sides do not have identical atom counts/charge."""

    atomsL, atomsR = _sideAtoms(left), _sideAtoms(right)
    if atomsL != atomsR:
        problems = [
            f"{el}: {atomsL.get(el, 0)} left vs {atomsR.get(el, 0)} right"
            for el in sorted(set(atomsL) | set(atomsR))
            if atomsL.get(el, 0) != atomsR.get(el, 0)
        ]
        raise RedoxBalanceError(
            f"Internal inconsistency in {context}: atoms do not balance "
            f"({'; '.join(problems)})."
        )

    qL, qR = _sideCharge(left), _sideCharge(right)
    if qL != qR:
        raise RedoxBalanceError(
            f"Internal inconsistency in {context}: charge does not balance "
            f"({qL:+d} left vs {qR:+d} right)."
        )


@dataclass
class HalfReaction:
    """One balanced half-reaction.

    Attributes:
        left:  mapping species -> coefficient on the left side.
        right: mapping species -> coefficient on the right side.
        medium: "acidic" or "basic".
        electronsTransferred: number of electrons in this half-reaction
            (always >= 1).
        isReduction: True if electrons appear on the left (gain of
            electrons), False if they appear on the right (oxidation).
    """

    left: dict[str, int]
    right: dict[str, int]
    medium: str
    electronsTransferred: int
    isReduction: bool

    def toBasic(self) -> "HalfReaction":
        """Return the equivalent half-reaction in basic medium."""

        if self.medium == "basic":
            return HalfReaction(
                left=dict(self.left),
                right=dict(self.right),
                medium="basic",
                electronsTransferred=self.electronsTransferred,
                isReduction=self.isReduction,
            )

        left = dict(self.left)
        right = dict(self.right)

        if "H^+" in left and "H^+" in right:
            raise RedoxBalanceError(
                f"H+ appears on both sides of '{self}'; cannot convert to "
                "basic medium."
            )

        nH = left.pop("H^+", 0) + right.pop("H^+", 0)
        # Neutralise H+ with OH- on both sides: H+ + OH- -> H2O.
        if "H^+" in self.left:
            _addInto(left, {"H2O": nH})
            _addInto(right, {"OH^-": nH})
        else:
            _addInto(right, {"H2O": nH})
            _addInto(left, {"OH^-": nH})

        _cancelAcross(left, right)

        return HalfReaction(
            left=left,
            right=right,
            medium="basic",
            electronsTransferred=self.electronsTransferred,
            isReduction=self.isReduction,
        )

    def __str__(self) -> str:
        return f"{_renderSide(self.left)} -> {_renderSide(self.right)}"


@dataclass
class BalancedEquation:
    """A fully balanced redox (or other) equation.

    Attributes:
        left:  mapping species -> coefficient on the left side.
        right: mapping species -> coefficient on the right side.
        medium: "acidic" or "basic".
        electronsTransferred: electrons moved per equation as written,
            or None when not determined (skeleton balancing does not
            compute oxidation states).
    """

    left: dict[str, int]
    right: dict[str, int]
    medium: str
    electronsTransferred: int | None = None

    def isAtomBalanced(self) -> bool:
        return _sideAtoms(self.left) == _sideAtoms(self.right)

    def isChargeBalanced(self) -> bool:
        return _sideCharge(self.left) == _sideCharge(self.right)

    def toBasic(self) -> "BalancedEquation":
        """Return the equivalent equation in basic medium."""

        if self.medium == "basic":
            return BalancedEquation(
                left=dict(self.left),
                right=dict(self.right),
                medium="basic",
                electronsTransferred=self.electronsTransferred,
            )

        left = dict(self.left)
        right = dict(self.right)

        if "H^+" in left and "H^+" in right:
            raise RedoxBalanceError(
                f"H+ appears on both sides of '{self}'; cannot convert to "
                "basic medium."
            )

        nH = left.pop("H^+", 0) + right.pop("H^+", 0)
        if "H^+" in self.left:
            _addInto(left, {"H2O": nH})
            _addInto(right, {"OH^-": nH})
        else:
            _addInto(right, {"H2O": nH})
            _addInto(left, {"OH^-": nH})

        _cancelAcross(left, right)

        return BalancedEquation(
            left=left,
            right=right,
            medium="basic",
            electronsTransferred=self.electronsTransferred,
        )

    def __str__(self) -> str:
        return f"{_renderSide(self.left)} -> {_renderSide(self.right)}"


# =============================================================
# Half-reaction balancing (the textbook algorithm)
# =============================================================

def balanceHalfReaction(
    reactant: str,
    product: str,
    medium: str = "acidic",
) -> HalfReaction:
    """
    Balance one half-reaction using the standard algorithm:

    1. balance every element except H and O (smallest integer multipliers),
    2. balance O by adding H2O,
    3. balance H by adding H+,
    4. balance charge by adding electrons.

    Args:
        reactant: species string of the half-reaction's reactant.
        product:  species string of the half-reaction's product.
        medium:   "acidic" (default) or "basic".  For basic medium the
                  acidic result is converted (H+ -> H2O + OH-).

    Returns:
        HalfReaction with electrons on the left (reduction) or right
        (oxidation), depending on the direction of electron flow.

    Raises:
        RedoxBalanceError: if the two species do not share the same
            non-H/O elements, change elements in inconsistent ratios, or
            no electrons are transferred (not a redox pair).
        FormulaParseError: if either species string is malformed.
    """

    if medium not in MEDIUMS:
        raise RedoxBalanceError(
            f"medium must be one of {MEDIUMS}, got {medium!r}."
        )

    reactantInfo = parseFormula(reactant)
    productInfo = parseFormula(product)

    if reactantInfo.isElectron() or productInfo.isElectron():
        raise RedoxBalanceError(
            "Do not pass electrons to balanceHalfReaction; they are added "
            "automatically when the charge is balanced."
        )

    backboneR = {el for el in reactantInfo.elements if el not in ("H", "O")}
    backboneP = {el for el in productInfo.elements if el not in ("H", "O")}

    if backboneR != backboneP:
        onlyR = sorted(backboneR - backboneP)
        onlyP = sorted(backboneP - backboneR)
        raise RedoxBalanceError(
            f"'{reactant}' and '{product}' are not a valid half-reaction "
            f"pair: elements {' '.join(onlyR)} appear only in the reactant "
            f"and elements {' '.join(onlyP)} only in the product (H and O "
            "are excluded from this check because they are balanced with "
            "H2O / H+)."
        )

    if not backboneR:
        # Pure H/O/electron chemistry such as O2 -> H2O or Fe^2+ -> Fe^3+
        # is fine; the steps below then only balance H, O and charge.
        pass

    # Step 1: balance non-H/O elements with the smallest integer
    # multipliers.  All backbone elements must scale with the same pair
    # of multipliers, i.e. the reactant:product atom ratio must be
    # identical for every backbone element.  With no backbone elements
    # (pure H/O/electron chemistry) both multipliers stay 1.
    multR = 1
    multP = 1
    if backboneR:
        elements = sorted(backboneR)
        firstR = reactantInfo.atomCount(elements[0])
        firstP = productInfo.atomCount(elements[0])
        for el in elements[1:]:
            cR = reactantInfo.atomCount(el)
            cP = productInfo.atomCount(el)
            if cR * firstP != cP * firstR:
                raise RedoxBalanceError(
                    f"Elements in '{reactant}' -> '{product}' change in "
                    f"inconsistent ratios (element {el}: {cR} -> {cP} while "
                    f"element {elements[0]}: {firstR} -> {firstP} implies a "
                    "different ratio); this is not a single valid "
                    "half-reaction."
                )
        g = gcd(firstR, firstP)
        multR = firstP // g
        multP = firstR // g

    rCounts = {el: reactantInfo.atomCount(el) * multR for el in reactantInfo.elements}
    pCounts = {el: productInfo.atomCount(el) * multP for el in productInfo.elements}

    # Step 2: balance O with H2O.
    oDiff = rCounts.get("O", 0) - pCounts.get("O", 0)
    waterLeft = max(0, -oDiff)
    waterRight = max(0, oDiff)

    # Step 3: balance H with H+.
    hLeft = rCounts.get("H", 0) + waterLeft * 2
    hRight = pCounts.get("H", 0) + waterRight * 2
    hDiff = hLeft - hRight
    protonLeft = max(0, -hDiff)
    protonRight = max(0, hDiff)

    left: dict[str, int] = {reactantInfo.formula: multR}
    right: dict[str, int] = {productInfo.formula: multP}
    # Use additive accumulation: the reactant/product may itself be H2O
    # or H^+, and the balancing water/protons must then add to it.
    if waterLeft:
        _addInto(left, {"H2O": waterLeft})
    if waterRight:
        _addInto(right, {"H2O": waterRight})
    if protonLeft:
        _addInto(left, {"H^+": protonLeft})
    if protonRight:
        _addInto(right, {"H^+": protonRight})

    # Step 4: balance charge with electrons.
    qLeft = _sideCharge(left)
    qRight = _sideCharge(right)
    gap = qLeft - qRight

    if gap == 0:
        raise RedoxBalanceError(
            f"'{reactant}' -> '{product}' is already atom- and "
            "charge-balanced before adding electrons: no electrons are "
            "transferred, so this is not a redox half-reaction.  Check "
            "the species (oxidation states must actually change)."
        )

    electrons = abs(gap)
    isReduction = gap > 0  # left side is too positive -> gains electrons
    if isReduction:
        left["e^-"] = electrons
    else:
        right["e^-"] = electrons

    _checkBalanced(left, right, f"balanceHalfReaction({reactant} -> {product})")

    half = HalfReaction(
        left=left,
        right=right,
        medium="acidic",
        electronsTransferred=electrons,
        isReduction=isReduction,
    )

    return half.toBasic() if medium == "basic" else half


# =============================================================
# Combining half-reactions
# =============================================================

def _coerceHalfReaction(
    half: HalfReaction | tuple[str, str],
    medium: str | None,
    role: str,
) -> HalfReaction:
    if isinstance(half, HalfReaction):
        return half
    if isinstance(half, tuple) and len(half) == 2:
        if medium is None:
            raise RedoxBalanceError(
                f"{role} was given as a (reactant, product) pair; a medium "
                "('acidic' or 'basic') is then required."
            )
        return balanceHalfReaction(half[0], half[1], medium)
    raise RedoxBalanceError(
        f"{role} must be a HalfReaction or a (reactant, product) string "
        f"pair, got {type(half).__name__}."
    )


def combineHalfReactions(
    reduction: HalfReaction | tuple[str, str],
    oxidation: HalfReaction | tuple[str, str],
    medium: str | None = None,
) -> BalancedEquation:
    """
    Combine a reduction and an oxidation half-reaction into one balanced
    equation: scale both so the electrons cancel, add the sides, cancel
    species that appear on both sides (H2O, H+, ...), and reduce the
    coefficients to smallest integers.

    Args:
        reduction: HalfReaction with electrons on the left, or a
            (reactant, product) string pair (then ``medium`` is required).
        oxidation: HalfReaction with electrons on the right, or a
            (reactant, product) string pair (then ``medium`` is required).
        medium: required only when half-reactions are given as string pairs.

    Returns:
        BalancedEquation with ``electronsTransferred`` set to the number
        of electrons moved per equation as written.

    Raises:
        RedoxBalanceError: on mismatched media, two reductions/two
            oxidations, or any inconsistency.
    """

    red = _coerceHalfReaction(reduction, medium, "reduction")
    ox = _coerceHalfReaction(oxidation, medium, "oxidation")

    if red.medium != ox.medium:
        raise RedoxBalanceError(
            f"Medium mismatch: reduction half is '{red.medium}' but "
            f"oxidation half is '{ox.medium}'.  Convert one with "
            "toBasic() so both use the same medium."
        )

    if not (red.isReduction and not ox.isReduction):
        raise RedoxBalanceError(
            "Both half-reactions have their electrons on the same side; "
            "a valid combination needs one reduction (electrons on the "
            "left) and one oxidation (electrons on the right)."
        )

    total = _lcm(red.electronsTransferred, ox.electronsTransferred)
    redFactor = total // red.electronsTransferred
    oxFactor = total // ox.electronsTransferred

    def scale(half: HalfReaction, factor: int) -> tuple[dict[str, int], dict[str, int]]:
        return (
            {s: c * factor for s, c in half.left.items()},
            {s: c * factor for s, c in half.right.items()},
        )

    redL, redR = scale(red, redFactor)
    oxL, oxR = scale(ox, oxFactor)

    left: dict[str, int] = {}
    right: dict[str, int] = {}
    _addInto(left, redL)
    _addInto(left, oxL)
    _addInto(right, redR)
    _addInto(right, oxR)

    # Electrons must cancel exactly.
    eLeft = left.pop("e^-", 0)
    eRight = right.pop("e^-", 0)
    if eLeft != eRight:
        raise RedoxBalanceError(
            f"Electrons did not cancel ({eLeft} left vs {eRight} right); "
            "this is an internal error in combineHalfReactions."
        )

    # Cancel H2O, H+ and any species that happens to appear on both sides.
    _cancelAcross(left, right)

    g = _gcdOfAll({**left, **right})
    if g > 1:
        left = {s: c // g for s, c in left.items()}
        right = {s: c // g for s, c in right.items()}

    _checkBalanced(left, right, "combineHalfReactions")

    return BalancedEquation(
        left=left,
        right=right,
        medium=red.medium,
        electronsTransferred=total // g,
    )


# =============================================================
# Skeleton equation balancing (the "smarter way")
# =============================================================

_ARROW_PATTERN = re.compile(r"\s*(?:->|=>|\u2192|=)\s*")


def balanceSkeletonEquation(
    equation: str,
    medium: str = "acidic",
) -> BalancedEquation:
    """
    Balance a whole skeleton equation directly, e.g.::

        balanceSkeletonEquation("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+")

    This is the "smarter way" that yields exactly the same result as the
    half-reaction method: it solves the linear system "atoms balance and
    charge balances" exactly (integer nullspace), treating H2O and H+
    (acidic medium) or H2O and OH- (basic medium) as unknown species that
    may be needed on either side.  If the equation balances without
    H2O/H+/OH- (e.g. a simple precipitation or electron-transfer
    equation), those species simply come out with zero coefficients.

    Args:
        equation: skeleton equation string, species separated by ``+``
            (with spaces), sides separated by ``->``, ``=>``, a Unicode
            arrow or ``=``.
        medium: "acidic" (default) or "basic"; decides which auxiliary
            species (H+ / OH-) may be inserted.

    Returns:
        BalancedEquation (electronsTransferred is None; computing it
        requires oxidation-state analysis, use the half-reaction API if
        you need it).

    Raises:
        RedoxBalanceError: descriptive failure if the equation cannot be
            balanced uniquely (missing/extra species, ambiguous systems,
            species on the wrong side, ...).
        FormulaParseError: if any species string is malformed.
    """

    if medium not in MEDIUMS:
        raise RedoxBalanceError(
            f"medium must be one of {MEDIUMS}, got {medium!r}."
        )

    parts = _ARROW_PATTERN.split(equation.strip())
    if len(parts) != 2 or not parts[0] or not parts[1]:
        raise RedoxBalanceError(
            f"Could not split '{equation}' into two sides; separate the "
            "sides with '->' (or '=>', a Unicode arrow, or '=')."
        )

    def splitSide(text: str, sideName: str) -> list[str]:
        tokens = [t.strip() for t in re.split(r"\s+\+\s+", text.strip())]
        if not tokens or any(not t for t in tokens):
            raise RedoxBalanceError(
                f"Empty species on the {sideName} side of '{equation}'; "
                "separate species with ' + ' (spaces around the plus)."
            )
        seen: set[str] = set()
        for token in tokens:
            canonical = parseFormula(token).formula
            if canonical in _ELECTRON_SPECIES:
                raise RedoxBalanceError(
                    f"'{token}' on the {sideName} side must not be listed "
                    "in a skeleton equation: a complete equation has no "
                    "free electrons.  Use balanceHalfReaction and "
                    "combineHalfReactions to work with half-reactions."
                )
            if canonical in seen:
                raise RedoxBalanceError(
                    f"'{token}' appears more than once on the {sideName} "
                    f"side of '{equation}'."
                )
            seen.add(canonical)
        return tokens

    leftTokens = splitSide(parts[0], "left")
    rightTokens = splitSide(parts[1], "right")

    if set(leftTokens) & set(rightTokens):
        shared = sorted(set(leftTokens) & set(rightTokens))
        raise RedoxBalanceError(
            f"Species {shared} appear on both sides of the arrow; remove "
            "spectator duplicates from the skeleton equation."
        )

    infos = [parseFormula(t) for t in leftTokens + rightTokens]
    leftInfos = infos[: len(leftTokens)]
    rightInfos = infos[len(leftTokens):]

    allElements = sorted({el for info in infos for el in info.elements})
    backbone = [el for el in allElements if el not in ("H", "O")]

    for el in backbone:
        inLeft = any(info.atomCount(el) > 0 for info in leftInfos)
        inRight = any(info.atomCount(el) > 0 for info in rightInfos)
        if inLeft != inRight:
            side = "left" if inLeft else "right"
            raise RedoxBalanceError(
                f"Element {el} appears only on the {side} side; no "
                "assignment of positive coefficients can balance it.  "
                "Check that the equation lists all species of the "
                "reaction."
            )

    def solveSystem(columns: list[FormulaInfo]) -> list[list[Fraction]]:
        """Nullspace basis of (element rows + charge row) x species cols.

        Element rows are derived from the columns themselves, so the H
        and O rows appear automatically when the auxiliary species
        (H2O / H+ / OH-) are part of the system.
        """

        columnElements = sorted({el for info in columns for el in info.elements})
        rows: list[list[Fraction]] = []
        for el in columnElements:
            rows.append(
                [Fraction(info.atomCount(el)) for info in columns]
            )
        rows.append([Fraction(info.charge) for info in columns])
        return _nullspace(rows)

    nSpecies = len(infos)

    # --- Phase 1: solve without auxiliary species ---------------------
    solution: list[int] | None = None
    phase1Basis = solveSystem(infos)
    if len(phase1Basis) == 1:
        candidate = _integerize(phase1Basis[0])
        # Orient: first nonzero skeleton coefficient positive.
        first = next((v for v in candidate if v != 0), 0)
        if first < 0:
            candidate = [-v for v in candidate]
        signsOk = all(
            v != 0 and ((v > 0) == (i < len(leftTokens)))
            for i, v in enumerate(candidate)
        )
        if signsOk:
            solution = candidate

    # --- Phase 2: solve with H2O / H+ (or OH-) as unknowns ------------
    # Only auto-insert the auxiliary species the skeleton does not
    # already list (a listed H2O / H+ / OH- is balanced as a regular
    # species in phase 1).
    skeletonCanonical = {
        parseFormula(token).formula for token in leftTokens + rightTokens
    }
    auxNames = [
        name
        for name in ("H2O", "H+" if medium == "acidic" else "OH^-")
        if parseFormula(name).formula not in skeletonCanonical
    ]
    if solution is None:
        auxInfos = [parseFormula(name) for name in auxNames]
        basis = solveSystem(infos + auxInfos)

        if len(basis) == 0:
            raise RedoxBalanceError(
                f"'{equation}' cannot be balanced even with H2O and "
                f"{'H+' if medium == 'acidic' else 'OH-'} inserted "
                "freely: no combination of positive species amounts "
                "balances atoms and charge.  Check the species and "
                "their sides."
            )
        if len(basis) > 1:
            raise RedoxBalanceError(
                f"'{equation}' does not have a unique balance (the linear "
                "system has more than one independent solution).  Balance "
                "it with balanceHalfReaction + combineHalfReactions "
                "instead, choosing the redox couples explicitly."
            )

        vec = _integerize(basis[0])
        firstIdx = next(
            (i for i, v in enumerate(vec[:nSpecies]) if v != 0), None
        )
        if firstIdx is not None and (vec[firstIdx] > 0) != (
            firstIdx < len(leftTokens)
        ):
            vec = [-v for v in vec]
        main = vec[:nSpecies]

        zeroSpecies = [t for t, v in zip(leftTokens + rightTokens, main) if v == 0]
        if zeroSpecies:
            raise RedoxBalanceError(
                f"Species {zeroSpecies} end up with coefficient 0: no "
                f"valid balance of '{equation}' uses them.  The redox "
                "couple is probably incomplete (e.g. the reducing or "
                "oxidising partner is missing)."
            )

        wrongSide = [
            t for t, v, isLeft in zip(leftTokens + rightTokens, main,
                                      [True] * len(leftTokens)
                                      + [False] * len(rightTokens))
            if (v > 0) != isLeft
        ]
        if wrongSide:
            raise RedoxBalanceError(
                f"Balancing places {wrongSide} on the other side of the "
                f"arrow; check the direction of '{equation}'."
            )

        solution = vec

    # --- Assemble the BalancedEquation --------------------------------
    left: dict[str, int] = {}
    right: dict[str, int] = {}
    allTokens = leftTokens + rightTokens + auxNames
    for token, coeff in zip(allTokens, solution):
        if coeff > 0:
            left[parseFormula(token).formula] = coeff
        elif coeff < 0:
            right[parseFormula(token).formula] = -coeff

    _checkBalanced(left, right, f"balanceSkeletonEquation({equation!r})")

    return BalancedEquation(left=left, right=right, medium=medium)


# =============================================================
# Checking a proposed balance
# =============================================================

RedoxBalanceVerdict = Literal[
    "not a solution", "possible solution", "only solution"
]

_COEFF_TOKEN_PATTERN = re.compile(r"^(\d+)\s*(.*)$")


def _parseProposedSide(
    text: str, sideName: str, equation: str
) -> list[tuple[FormulaInfo, int]]:
    """Parse one side of a proposed balance into (formulaInfo, coefficient).

    Each token is a species with an optional leading integer coefficient
    (default 1): ``2MnO4^-``, ``1H2O2``, ``H2O``.
    """

    tokens = [t.strip() for t in re.split(r"\s+\+\s+", text.strip())]
    if not tokens or any(not t for t in tokens):
        raise RedoxBalanceError(
            f"Empty species on the {sideName} side of '{equation}'; "
            "separate species with ' + ' (spaces around the plus)."
        )

    parsed: list[tuple[FormulaInfo, int]] = []
    seen: set[str] = set()
    for token in tokens:
        match = _COEFF_TOKEN_PATTERN.match(token)
        if match and match.group(2).strip():
            coeff = int(match.group(1))
            speciesText = match.group(2).strip()
        elif match:
            raise RedoxBalanceError(
                f"'{token}' on the {sideName} side of '{equation}' has a "
                "coefficient but no species."
            )
        else:
            coeff = 1
            speciesText = token

        if coeff == 0:
            raise RedoxBalanceError(
                f"'{token}' on the {sideName} side of '{equation}' has "
                "coefficient 0; drop the species from the equation "
                "instead of writing 0."
            )

        info = parseFormula(speciesText)
        if info.formula in _ELECTRON_SPECIES:
            raise RedoxBalanceError(
                f"'{speciesText}' on the {sideName} side must not be "
                "listed in a proposed complete equation: a complete "
                "equation has no free electrons.  Use "
                "balanceHalfReaction / combineHalfReactions to work with "
                "half-reactions."
            )
        if info.formula in seen:
            raise RedoxBalanceError(
                f"'{speciesText}' appears more than once on the "
                f"{sideName} side of '{equation}'; combine the "
                "coefficients instead."
            )
        seen.add(info.formula)
        parsed.append((info, coeff))

    return parsed


def redoxBalanceVerdict(equation: str) -> RedoxBalanceVerdict:
    """Classify a proposed (fully coefficiented) redox equation.

    Answers the question "is this a possible solution to a skeleton
    equation?" — useful when the skeleton has more than one atom- and
    charge-balanced solution (e.g. ``MnO4^- + H2O2 + H+ -> ...``, where
    peroxide can also disproportionate on its own) and
    ``balanceSkeletonEquation`` refuses to pick one.

    Args:
        equation: proposed equation with explicit integer coefficients,
            e.g. ``"2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 5O2 + 8H2O"``.
            A missing coefficient means 1; species are separated by
            ``+`` (with spaces), sides by ``->``, ``=>``, a Unicode
            arrow or ``=``.

    Returns:
        One of:

        - ``"not a solution"``: the atoms and/or the charge do not
          balance (well-formed but wrong).
        - ``"possible solution"``: atoms and charge balance, but this is
          not *the* unique lowest-terms balance of the species as
          written: either the species set admits several independent
          balances (ambiguous skeleton), or the coefficients share a
          common factor > 1 (the same reaction scaled up).
        - ``"only solution"``: atoms and charge balance, the
          coefficients are in lowest terms, and the species set as
          written admits exactly one balance (up to scaling) — i.e.
          ``balanceSkeletonEquation`` on the same equation would return
          exactly this balance.

    Raises:
        RedoxBalanceError: on structural problems: no/wrong arrow,
            empty species, a coefficient of 0, a coefficient without a
            species, duplicated species, or free electrons (a complete
            equation never has them).
        FormulaParseError: if any species string is malformed.
    """

    parts = _ARROW_PATTERN.split(equation.strip())
    if len(parts) != 2 or not parts[0] or not parts[1]:
        raise RedoxBalanceError(
            f"Could not split '{equation}' into two sides; separate the "
            "sides with '->' (or '=>', a Unicode arrow, or '=')."
        )

    left = _parseProposedSide(parts[0], "left", equation)
    right = _parseProposedSide(parts[1], "right", equation)

    shared = (
        {info.formula for info, _ in left}
        & {info.formula for info, _ in right}
    )
    if shared:
        raise RedoxBalanceError(
            f"Species {sorted(shared)} appear on both sides of the "
            f"arrow of '{equation}'; a balance never lists a species "
            "twice."
        )

    infos = [info for info, _ in left] + [info for info, _ in right]
    coeffs = [c for _, c in left] + [-c for _, c in right]

    # 1) Atoms and charge must balance (all residuals zero).
    elements = sorted({el for info in infos for el in info.elements})
    for el in elements:
        residual = sum(
            c * info.atomCount(el) for info, c in zip(infos, coeffs)
        )
        if residual != 0:
            return "not a solution"
    chargeResidual = sum(c * info.charge for info, c in zip(infos, coeffs))
    if chargeResidual != 0:
        return "not a solution"

    # 2) Lowest terms: a scaled-up copy of a balance is not "the" answer.
    common = 0
    for c in coeffs:
        common = gcd(common, abs(c))
    if common > 1:
        return "possible solution"

    # 3) Uniqueness: the proposal itself is a nullspace vector of the
    # (element rows + charge row) x species matrix, so the balance is
    # unique (up to scaling) exactly when that nullspace is 1-dimensional.
    # H2O / H+ / OH- omitted from the proposal can never enlarge this
    # nullspace (no subset of them is atom+charge balanced by itself),
    # so no auxiliary-species phase is needed here.
    rows = [
        [Fraction(info.atomCount(el)) for info in infos] for el in elements
    ]
    rows.append([Fraction(info.charge) for info in infos])

    if len(_nullspace(rows)) == 1:
        return "only solution"
    return "possible solution"


def isBalancedRedox(equation: str) -> bool:
    """Return True if a proposed equation is a valid redox balance.

    Convenience wrapper around :func:`redoxBalanceVerdict`: True exactly
    when the verdict is not ``"not a solution"``, i.e. when all atoms
    and the charge balance with positive integer coefficients.  Use
    :func:`redoxBalanceVerdict` when you also need to distinguish a
    unique balance from merely one of several possible ones.

    Example::

        isBalancedRedox("2MnO4^- + 5H2O2 + 6H^+ -> 2Mn^2+ + 5O2 + 8H2O")
        # -> True

        isBalancedRedox("2H^+ + 2MnO4^- + H2O2 -> 2Mn^2+ + 3O2 + 5H2O")
        # -> False

    Raises:
        RedoxBalanceError: on structural problems (see
            :func:`redoxBalanceVerdict`).
        FormulaParseError: if any species string is malformed.
    """

    return redoxBalanceVerdict(equation) != "not a solution"
