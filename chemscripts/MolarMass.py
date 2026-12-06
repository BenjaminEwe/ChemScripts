"""
MolarMass.py — molar mass of a chemical species from its formula string
(OpenStax Chemistry 2e, Chapters 2-3).

Provides:

- ``molarMass``            molar mass in g/mol from a formula string such as
                           ``"C8H10N4O2"`` or ``"Pu(NO3)2"``.
- ``molarMassBreakdown``   the same, but returns the per-element atom counts,
                           mass contributions and percentage mass contributions
                           so results can be checked by hand.
- ``ATOMIC_MASSES``        the loaded atomic mass database (element symbol ->
                           standard atomic weight in g/mol).

Formula notation is the same as in ``ChemFormula.parseFormula``: element symbols
with optional multipliers and parentheses/brackets (``H2O``, ``Ca(OH)2``,
``Fe(CN)6``), optionally with a charge (``SO4^2-``) which does not affect
the mass.  Hydrates are also accepted with a dot separator:
``CuSO4·5H2O``, ``CuSO4.5H2O`` or ``CuSO4*5H2O``; each dot-separated part
may carry a leading integer multiplier (``5H2O``).

Atomic masses come from ``AtomicMasses.json`` (IUPAC 2021 standard atomic
weights; for the elements that have no standard atomic weight — Tc, Pm and
the synthetic elements — the mass number of the longest-lived isotope is
used, which is the usual textbook convention).  An ``atomicMasses`` keyword
argument lets callers override or extend individual masses, e.g. for
isotope problems (``molarMass("D2O", atomicMasses={"D": 2.014})``).

Everything fails hard with a descriptive error on invalid input
(guideline 1).
"""

from __future__ import annotations

import json
import os
import re

from .ChemFormula import FormulaParseError, parseFormula

# =============================================================
# Atomic mass database
# =============================================================

_DATA_FILE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "AtomicMasses.json"
)

try:
    with open(_DATA_FILE, encoding="utf-8") as _fh:
        ATOMIC_MASSES: dict[str, float] = json.load(_fh)
except (OSError, json.JSONDecodeError) as exc:
    raise RuntimeError(
        f"Could not load the atomic mass database '{_DATA_FILE}': {exc}"
    ) from exc


class MolarMassError(ValueError):
    """Raised when a molar mass cannot be computed from a formula."""


# =============================================================
# Hydrate-aware formula segmentation
# =============================================================

_HYDRATE_SPLIT_RE = re.compile(r"[·•*.]")
_LEADING_MULTIPLIER_RE = re.compile(r"^(\d+)(.*)$", re.DOTALL)


def _parseSegment(segment: str, full: str) -> tuple[int, dict[str, int]]:
    """Parse one dot-separated formula part into (multiplier, element counts)."""

    text = segment.strip()
    if not text:
        raise MolarMassError(
            f"Empty formula part in '{full}' (stray hydrate separator)."
        )

    multiplier = 1
    body = text
    match = _LEADING_MULTIPLIER_RE.match(text)
    if match:
        digits, body = match.groups()
        if digits.startswith("0"):
            raise MolarMassError(
                f"Multiplier '{digits}' in '{full}' has a leading zero or is "
                "zero; multipliers must be positive integers."
            )
        multiplier = int(digits)
        body = body.strip()
        if not body:
            raise MolarMassError(
                f"Multiplier {multiplier} in '{full}' is not followed by "
                "any elements."
            )

    return multiplier, parseFormula(body).elements


def _parseFormulaToCounts(formula: str) -> dict[str, int]:
    """Parse a formula (optionally a hydrate) into element -> atom count."""

    if not isinstance(formula, str):
        raise MolarMassError(
            f"Formula must be a string, got {type(formula).__name__}."
        )

    text = formula.strip()
    if not text:
        raise MolarMassError("Formula string is empty.")

    counts: dict[str, int] = {}
    for segment in _HYDRATE_SPLIT_RE.split(text):
        multiplier, partCounts = _parseSegment(segment, text)
        for element, count in partCounts.items():
            counts[element] = counts.get(element, 0) + count * multiplier

    return counts


# =============================================================
# Public API
# =============================================================

def molarMassBreakdown(
    formula: str, *, atomicMasses: dict[str, float] | None = None
) -> dict[str, tuple[int, float, float]]:
    """
    Break a formula down into per-element atom counts, mass contributions
    and percentage mass contributions.

    Args:
        formula: Chemical formula string, e.g. ``"C8H10N4O2"``,
            ``"Pu(NO3)2"``, ``"Fe^3+"`` or the hydrate ``"CuSO4·5H2O"``.
        atomicMasses: Optional mapping element symbol -> atomic mass in
            g/mol that overrides entries from ``AtomicMasses.json`` (or adds
            new symbols, e.g. isotopes such as ``"D"``).

    Returns:
        Dictionary mapping element symbol ->
        ``(atomCount, massContribution, percentByMass)`` where
        ``massContribution`` is ``atomCount * atomicMass`` in g/mol and
        ``percentByMass`` is the element's share of the total molar mass
        in percent (0-100).  Keys are sorted alphabetically.

    Raises:
        MolarMassError: if the formula is malformed, empty, or contains an
            element that has no known atomic mass.
        FormulaParseError: if the formula body cannot be parsed (re-raised
            from ``ChemFormula.parseFormula`` with a descriptive message).
    """

    counts = _parseFormulaToCounts(formula)

    masses = dict(ATOMIC_MASSES)
    if atomicMasses:
        masses.update(atomicMasses)

    missing = sorted(el for el in counts if el not in masses)
    if missing:
        raise MolarMassError(
            f"No atomic mass known for element(s) {', '.join(missing)} in "
            f"'{formula}': not in the atomic mass database "
            f"({len(ATOMIC_MASSES)} elements).  Pass an explicit mass via "
            "the 'atomicMasses' argument if this is an isotope or custom "
            "species."
        )

    contributions = {
        element: counts[element] * masses[element] for element in sorted(counts)
    }
    total = sum(contributions.values())
    return {
        element: (
            counts[element],
            contribution,
            100.0 * contribution / total,
        )
        for element, contribution in contributions.items()
    }


def molarMass(
    formula: str, *, atomicMasses: dict[str, float] | None = None
) -> float:
    """
    Compute the molar mass of a chemical species from its formula string.

    Args:
        formula: Chemical formula string, e.g. ``"C8H10N4O2"`` (caffeine,
            194.194 g/mol), ``"Pu(NO3)2"`` (368.008 g/mol), ``"Fe^3+"`` or
            the hydrate ``"CuSO4·5H2O"`` (249.677 g/mol).  Dot-separated
            hydrate parts may carry a leading integer multiplier.
        atomicMasses: Optional mapping element symbol -> atomic mass in
            g/mol overriding ``AtomicMasses.json`` entries, e.g.
            ``{"D": 2.014}`` for a deuterium isotope problem.

    Returns:
        The molar mass in g/mol.

    Raises:
        MolarMassError: if the formula is malformed, empty, or contains an
            element with no known atomic mass.
        FormulaParseError: if the formula body cannot be parsed.
    """

    breakdown = molarMassBreakdown(formula, atomicMasses=atomicMasses)
    return sum(contribution for _, contribution, _ in breakdown.values())
