"""
ElectronConfig.py — ground-state electron configurations of neutral atoms
(OpenStax Chemistry 2e, Chapter 6).

Provides:

- ``electronConfiguration``  the ground-state electron configuration of a
                             neutral atom, formatted like
                             ``"1s^2 2s^2 2p^6"``.
- ``ELEMENT_SYMBOLS``        the loaded element database (element symbol ->
                             atomic number, Z = 1..118).

The atom is specified either by its element symbol (``"Fe"``) or its atomic
number (``26``).  Electrons are filled in Aufbau (Madelung) order

    1s 2s 2p 3s 3p 4s 3d 4p 5s 4d 5p 6s 4f 5d 6p 7s 5f 6d 7p

and the known ground-state exceptions to that order (Cr, Cu, Nb, Mo, Ru, Rh,
Pd, Ag, La, Ce, Gd, Pt, Au, Ac, Th, Pa, U, Np, Cm, Lr) are applied on top, so
``electronConfiguration("Cr")`` correctly returns
``"1s^2 2s^2 2p^6 3s^2 3p^6 3d^5 4s^1"`` rather than the naive ``...3d^4
4s^2``.

Configurations are written in filling order (e.g. iron's ``4s`` before its
``3d``), which is the convention used when writing full configurations by
hand.

Only neutral atoms are supported for now; ions are a planned extension.

Everything fails hard with a descriptive ``ElectronConfigError`` on invalid
input (guideline 1).
"""

from __future__ import annotations

import json
import os

# =============================================================
# Element symbol database
# =============================================================

_DATA_FILE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "ElementSymbols.json"
)

try:
    with open(_DATA_FILE, encoding="utf-8") as _fh:
        ELEMENT_SYMBOLS: dict[str, int] = json.load(_fh)
except (OSError, json.JSONDecodeError) as exc:
    raise RuntimeError(
        f"Could not load the element symbol database '{_DATA_FILE}': {exc}"
    ) from exc

_MAX_ATOMIC_NUMBER = max(ELEMENT_SYMBOLS.values())


class ElectronConfigError(ValueError):
    """Raised when an electron configuration cannot be produced."""


def _atomicNumberFromElement(element) -> int:
    """Resolve an element symbol (str) or atomic number (int) to Z."""

    if isinstance(element, bool):
        raise ElectronConfigError(
            "Element must be an element symbol string or an atomic number, "
            f"got a bool ({element!r})."
        )

    if isinstance(element, int):
        if not 1 <= element <= _MAX_ATOMIC_NUMBER:
            raise ElectronConfigError(
                f"Atomic number must be between 1 and {_MAX_ATOMIC_NUMBER}, "
                f"got {element}."
            )
        return element

    if isinstance(element, str):
        symbol = element.strip()
        if symbol in ELEMENT_SYMBOLS:
            return ELEMENT_SYMBOLS[symbol]

        # Suggest the properly capitalised symbol when only the case differs,
        # and the atomic number when a bare number was passed as a string.
        casingHint = ""
        for known in ELEMENT_SYMBOLS:
            if known.lower() == symbol.lower():
                casingHint = f" Element symbols are case-sensitive: '{known}'."
                break
        numericHint = ""
        if symbol.isdigit():
            numericHint = (
                " To specify an atom by atomic number, pass it as an int, "
                "not a string."
            )
        raise ElectronConfigError(
            f"Unknown element symbol {element!r}.{casingHint}{numericHint}"
        )

    raise ElectronConfigError(
        "Element must be an element symbol string or an atomic number, got "
        f"{type(element).__name__} ({element!r})."
    )


# =============================================================
# Aufbau filling order and ground-state exceptions
# =============================================================

# (n, l) subshells in Madelung (n + l, then n) filling order with their
# capacities 2(2l + 1).
_FILL_ORDER: tuple[tuple[int, str, int], ...] = (
    (1, "s", 2),
    (2, "s", 2), (2, "p", 6),
    (3, "s", 2), (3, "p", 6),
    (4, "s", 2), (3, "d", 10), (4, "p", 6),
    (5, "s", 2), (4, "d", 10), (5, "p", 6),
    (6, "s", 2), (4, "f", 14), (5, "d", 10), (6, "p", 6),
    (7, "s", 2), (5, "f", 14), (6, "d", 10), (7, "p", 6),
)

# Subshell label -> (n, l) index into _FILL_ORDER, built once for overrides.
_LABEL_TO_INDEX: dict[str, int] = {
    f"{n}{l}": index for index, (n, l, _cap) in enumerate(_FILL_ORDER)
}

# Elements whose ground-state configuration deviates from the Aufbau
# prediction: atomic number -> {subshell label: actual electron count}.
# Subshells not listed keep their Aufbau count; a count of 0 empties a
# subshell (e.g. palladium's 5s).  Values are the experimentally observed
# ground states (NIST Atomic Spectra Database).
_AUFBAU_EXCEPTIONS: dict[int, dict[str, int]] = {
    24: {"3d": 5, "4s": 1},        # Cr  — [Ar] 3d5 4s1
    29: {"3d": 10, "4s": 1},       # Cu  — [Ar] 3d10 4s1
    41: {"4d": 4, "5s": 1},        # Nb  — [Kr] 4d4 5s1
    42: {"4d": 5, "5s": 1},        # Mo  — [Kr] 4d5 5s1
    44: {"4d": 7, "5s": 1},        # Ru  — [Kr] 4d7 5s1
    45: {"4d": 8, "5s": 1},        # Rh  — [Kr] 4d8 5s1
    46: {"4d": 10, "5s": 0},       # Pd  — [Kr] 4d10 (empty 5s)
    47: {"4d": 10, "5s": 1},       # Ag  — [Kr] 4d10 5s1
    57: {"4f": 0, "5d": 1, "6s": 2},   # La — [Xe] 5d1 6s2
    58: {"4f": 1, "5d": 1, "6s": 2},   # Ce — [Xe] 4f1 5d1 6s2
    64: {"4f": 7, "5d": 1, "6s": 2},   # Gd — [Xe] 4f7 5d1 6s2
    78: {"4f": 14, "5d": 9, "6s": 1},  # Pt — [Xe] 4f14 5d9 6s1
    79: {"4f": 14, "5d": 10, "6s": 1}, # Au — [Xe] 4f14 5d10 6s1
    89: {"5f": 0, "6d": 1, "7s": 2},   # Ac — [Rn] 6d1 7s2
    90: {"5f": 0, "6d": 2, "7s": 2},   # Th — [Rn] 6d2 7s2
    91: {"5f": 2, "6d": 1, "7s": 2},   # Pa — [Rn] 5f2 6d1 7s2
    92: {"5f": 3, "6d": 1, "7s": 2},   # U  — [Rn] 5f3 6d1 7s2
    93: {"5f": 4, "6d": 1, "7s": 2},   # Np — [Rn] 5f4 6d1 7s2
    96: {"5f": 7, "6d": 1, "7s": 2},   # Cm — [Rn] 5f7 6d1 7s2
    103: {"5f": 14, "6d": 0, "7s": 2, "7p": 1},  # Lr — [Rn] 5f14 7s2 7p1
}


def _groundStateCounts(atomicNumber: int) -> list[int]:
    """
    Electron count per subshell (in ``_FILL_ORDER`` order) for a neutral atom.

    Fills by Aufbau order, then applies the ground-state exception table for
    the element.  Fails hard if the resulting counts do not sum to the atomic
    number or violate a subshell capacity (would indicate a bug here, not bad
    user input).
    """

    counts = [0] * len(_FILL_ORDER)

    remaining = atomicNumber
    for index, (_n, _l, capacity) in enumerate(_FILL_ORDER):
        if remaining <= 0:
            break
        placed = min(capacity, remaining)
        counts[index] = placed
        remaining -= placed

    if remaining != 0:
        raise ElectronConfigError(
            f"Internal error: could not place {atomicNumber} electrons in the "
            f"available subshells ({remaining} left over)."
        )

    overrides = _AUFBAU_EXCEPTIONS.get(atomicNumber)
    if overrides is not None:
        for label, count in overrides.items():
            index = _LABEL_TO_INDEX.get(label)
            if index is None:
                raise ElectronConfigError(
                    f"Internal error: exception entry '{label}' for atomic "
                    f"number {atomicNumber} is not a known subshell."
                )
            capacity = _FILL_ORDER[index][2]
            if not 0 <= count <= capacity:
                raise ElectronConfigError(
                    f"Internal error: exception entry '{label}' for atomic "
                    f"number {atomicNumber} holds {count} electrons, outside "
                    f"the 0..{capacity} capacity."
                )
            counts[index] = count

        if sum(counts) != atomicNumber:
            raise ElectronConfigError(
                f"Internal error: the exception table for atomic number "
                f"{atomicNumber} does not conserve the electron count "
                f"(sum is {sum(counts)})."
            )

    return counts


# =============================================================
# Public API
# =============================================================


def electronConfiguration(element) -> str:
    """
    Ground-state electron configuration of a neutral atom.

    Args:
        element: The atom to configure, either its element symbol
            (``"Fe"``, case-sensitive) or its atomic number (``26``).

    Returns:
        The configuration as a string in filling order with caret
        superscripts, e.g. ``"1s^2 2s^2 2p^6"`` for neon.  Subshells left
        empty by ground-state exceptions (e.g. palladium's 5s) are omitted.

    Raises:
        ElectronConfigError: if ``element`` is not an int in 1..118 or a
            recognised element symbol.

    Examples:
        >>> electronConfiguration("Ne")
        '1s^2 2s^2 2p^6'
        >>> electronConfiguration(26)
        '1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^6'
        >>> electronConfiguration("Cr")
        '1s^2 2s^2 2p^6 3s^2 3p^6 3d^5 4s^1'
    """

    atomicNumber = _atomicNumberFromElement(element)
    counts = _groundStateCounts(atomicNumber)

    parts = [
        f"{n}{l}^{count}"
        for (n, l, _capacity), count in zip(_FILL_ORDER, counts)
        if count > 0
    ]

    return " ".join(parts)
