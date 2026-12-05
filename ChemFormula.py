"""
ChemFormula.py — shared chemical-formula parser.

The single parser used across the package: ``Redox`` uses it to balance
equations, ``MolarMass`` to compute molar masses, and any future module
that needs element counts from a formula string should use it too.

Provides:

- ``parseFormula``          parse a chemical species string into element
                            counts + charge.
- ``FormulaInfo``           the parsed-formula dataclass.
- ``FormulaParseError``     raised on any malformed species string.

Notation:
- Element symbols with optional multipliers and parentheses/brackets, e.g.
  ``H2O``, ``Fe``, ``Cr2O7``, ``Ca(OH)2``, ``Fe(CN)6``.
- Charges are written after a ``^``: ``MnO4^-``, ``Fe^2+``, ``Fe^{3+}``,
  ``SO4^2-``.  A bare trailing sign directly after an element or closing
  parenthesis also means a magnitude-1 charge: ``H+``, ``OH-``.  ``Fe3+``
  is NOT accepted (ambiguous) — write ``Fe^3+``.
- The electron is written ``e^-`` (or ``e-``).

Everything fails hard with a descriptive error on invalid input
(guideline 1).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field


# =============================================================
# Errors
# =============================================================

class FormulaParseError(ValueError):
    """Raised when a chemical formula cannot be parsed."""


# =============================================================
# Formula parsing
# =============================================================

@dataclass(frozen=True)
class FormulaInfo:
    """Parsed chemical formula.

    Attributes:
        formula:  canonical string form of the species (uses ``^`` charge
                  notation).  Two spellings of the same species parse to
                  the same canonical string, so canonical strings can be
                  used safely as dictionary keys.
        elements: mapping element symbol -> atom count.
        charge:   net charge in units of the elementary charge
                  (positive for cations, negative for anions, 0 neutral).
    """

    formula: str
    elements: dict[str, int] = field(default_factory=dict)
    charge: int = 0

    def atomCount(self, element: str) -> int:
        return self.elements.get(element, 0)

    def isElectron(self) -> bool:
        return self.formula == "e^-"


def _parseGroup(text: str, pos: int, top: bool) -> tuple[dict[str, int], int]:
    """Recursively parse a formula body starting at ``pos``."""

    counts: dict[str, int] = {}
    n = len(text)

    while pos < n:
        ch = text[pos]

        if ch in "([{":
            openCh, closeCh = ch, {"(": ")", "[": "]", "{": "}"}[ch]
            depth = 1
            end = pos + 1
            while end < n and depth:
                if text[end] == openCh:
                    depth += 1
                elif text[end] == closeCh:
                    depth -= 1
                end += 1
            if depth:
                raise FormulaParseError(
                    f"Unbalanced '{openCh}' in formula '{text}'."
                )
            inner, _ = _parseGroup(text[pos + 1 : end - 1], 0, top=False)
            pos = end
            mult, pos = _readDigits(text, pos, text)
            if mult == 0:
                mult = 1  # no explicit multiplier -> exactly one group
            for el, c in inner.items():
                counts[el] = counts.get(el, 0) + c * mult

        elif ch in ")]}":
            raise FormulaParseError(
                f"Unbalanced '{ch}' in formula '{text}'."
            )

        elif ch.isupper():
            symbol = ch
            pos += 1
            while pos < n and text[pos].islower():
                symbol += text[pos]
                pos += 1
            count, pos = _readDigits(text, pos, text)
            if count == 0:
                count = 1
            counts[symbol] = counts.get(symbol, 0) + count

        else:
            raise FormulaParseError(
                f"Unexpected character '{ch}' in formula '{text}' at "
                f"position {pos}."
            )

    if top and pos != n:  # pragma: no cover - defensive
        raise FormulaParseError(f"Trailing characters in formula '{text}'.")

    if not counts:
        raise FormulaParseError(f"Formula '{text}' contains no elements.")

    return counts, pos


def _readDigits(text: str, pos: int, full: str) -> tuple[int, int]:
    start = pos
    while pos < len(text) and text[pos].isdigit():
        pos += 1
    if start == pos:
        return 0, pos
    digits = text[start:pos]
    if digits.startswith("0"):
        raise FormulaParseError(
            f"Multiplier '{digits}' in formula '{full}' has a leading zero "
            "or is zero; multipliers must be positive integers."
        )
    return int(digits), pos


_CHARGE_SUFFIX_RE = re.compile(r"^(\{)?(\d*)([+-])(?(1)\})$")


def _splitCharge(text: str) -> tuple[str, int]:
    """Split a species string into (body, charge), validating notation."""

    # Electron.
    if text in ("e-", "e^-"):
        return "e", -1

    # Explicit caret notation: MnO4^-, Fe^2+, Fe^{3+}.
    if "^" in text:
        body, _, chargePart = text.partition("^")
        if "^" in chargePart:
            raise FormulaParseError(
                f"Multiple '^' characters in species '{text}'."
            )
        match = _CHARGE_SUFFIX_RE.match(chargePart)
        if match is None:
            raise FormulaParseError(
                f"Invalid charge '{chargePart}' in species '{text}'; "
                "write charges as '^-', '^2-', '^+', '^2+' or '^{2-}'."
            )
        _, magnitude, sign = match.groups()
        mag = int(magnitude) if magnitude else 1
        if mag == 0:
            raise FormulaParseError(
                f"Charge magnitude 0 is not allowed in '{text}'."
            )
        if not body:
            raise FormulaParseError(f"Species '{text}' has no formula body.")
        return body, mag if sign == "+" else -mag

    # Bare trailing sign (magnitude 1), e.g. H+, OH-, NH4+.
    if text.endswith("+") or text.endswith("-"):
        sign = 1 if text.endswith("+") else -1
        body = text[:-1]
        if not body:
            raise FormulaParseError(f"Species '{text}' has no formula body.")
        if body[-1].isdigit():
            raise FormulaParseError(
                f"Ambiguous charge in species '{text}': a digit directly "
                "before a bare '+'/'-' sign could be part of the formula "
                "or the charge magnitude (compare 'NH4+' = NH4 with charge "
                "+1 against 'Fe2+' = Fe with charge +2).  Write the charge "
                "explicitly with caret notation, e.g. 'NH4^+' for ammonium "
                "or 'Fe^2+' for iron(II)."
            )
        return body, sign

    return text, 0


def parseFormula(species: str) -> FormulaInfo:
    """
    Parse a chemical species string into element counts and charge.

    Accepts parentheses/brackets and explicit charges in caret notation
    (``MnO4^-``, ``Fe^2+``, ``Fe^{3+}``) or a bare trailing sign for
    magnitude-1 charges (``H+``, ``OH-``).  ``e^-``/``e-`` parses as the
    free electron (no elements, charge -1).

    Args:
        species: The species string, e.g. ``"H2O"``, ``"Ca(OH)2"``,
            ``"MnO4^-"``.

    Returns:
        A ``FormulaInfo`` with the canonical formula string, element
        counts and net charge.

    Raises:
        FormulaParseError: on any malformed species string (descriptive).
    """

    if not isinstance(species, str):
        raise FormulaParseError(
            f"Species must be a string, got {type(species).__name__}."
        )

    text = species.strip()
    if not text:
        raise FormulaParseError("Species string is empty.")

    body, charge = _splitCharge(text)

    if body == "e":
        if charge != -1:
            raise FormulaParseError(
                f"Electron must carry charge -1, got {charge} in '{species}'."
            )
        return FormulaInfo(formula="e^-", elements={}, charge=-1)

    counts, _ = _parseGroup(body, 0, top=True)

    canonical = body
    if charge != 0:
        mag = abs(charge)
        sign = "+" if charge > 0 else "-"
        canonical = f"{body}^{'' if mag == 1 else mag}{sign}"

    return FormulaInfo(formula=canonical, elements=dict(counts), charge=charge)
