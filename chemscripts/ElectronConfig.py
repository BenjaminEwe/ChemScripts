"""
ElectronConfig.py — ground-state electron configurations of atoms and
simple ions (OpenStax Chemistry 2e, Chapter 6).

Provides:

- ``electronConfiguration``  the ground-state electron configuration of a
                             neutral atom or simple ion, formatted like
                             ``"1s^2 2s^2 2p^6"``.
- ``ELEMENT_SYMBOLS``        the loaded element database (element symbol ->
                             atomic number, Z = 1..118).

The species is specified either by its element symbol (``"Fe"``) or its
atomic number (``26``) for neutral atoms, or by an ion string in the
package's charge notation (``"Fe^2+"``, ``"Cl-"``, ``"O^2-"``).

Neutral atoms are filled in Aufbau (Madelung) order

    1s 2s 2p 3s 3p 4s 3d 4p 5s 4d 5p 6s 4f 5d 6p 7s 5f 6d 7p

and the known ground-state exceptions to that order (Cr, Cu, Nb, Mo, Ru, Rh,
Pd, Ag, La, Ce, Gd, Pt, Au, Ac, Th, Pa, U, Np, Cm, Lr) are applied on top, so
``electronConfiguration("Cr")`` correctly returns
``"1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^5"`` rather than the naive ``...3d^4
4s^2``.

Ions are built from the neutral atom's ground-state configuration, as in the
textbook treatment:

- **Cations** lose electrons from the outside in, one period group
  (``ns``, ``(n-2)f``, ``(n-1)d``, ``np``) at a time, highest ``n`` and
  highest angular momentum first.  Transition-metal cations therefore empty
  ``ns`` before ``(n-1)d`` — ``electronConfiguration("Fe^3+")`` is the
  neutral configuration with the two 4s electrons and one 3d electron
  removed (``... 3d^5``) — and lanthanide/actinide cations empty
  ``6s``/``5d``/``4f`` before the ``5p`` core (Eu^3+ is ``[Xe]4f^6``).
- **Anions** gain electrons in the Aufbau order, into the first subshells
  with free capacity: ``electronConfiguration("Cl-")`` adds one electron to
  3p, giving the argon configuration.

Configurations are written in filling order (e.g. iron's ``4s`` before its
``3d``), which is the convention used when writing full configurations by
hand.

Everything fails hard with a descriptive ``ElectronConfigError`` on invalid
input (guideline 1).
"""

from __future__ import annotations

import json
import os

from .ChemFormula import FormulaParseError, parseFormula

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


def _resolveSpecies(element) -> tuple[int, int]:
    """
    Resolve the ``element`` argument to ``(atomicNumber, charge)``.

    Accepts an atomic number (int, neutral atom) or a species string: a bare
    element symbol (``"Fe"``, case-sensitive) or an element symbol with a
    charge in the package's notation (``"Fe^2+"``, ``"Fe^{3+}"``, ``"Cl-"``),
    as parsed by ``ChemFormula.parseFormula``.
    """

    if isinstance(element, bool):
        raise ElectronConfigError(
            "Element must be an atomic number (int) or a species string, "
            f"got a bool ({element!r})."
        )

    if isinstance(element, int):
        if not 1 <= element <= _MAX_ATOMIC_NUMBER:
            raise ElectronConfigError(
                f"Atomic number must be between 1 and {_MAX_ATOMIC_NUMBER}, "
                f"got {element}."
            )
        return element, 0

    if isinstance(element, str):
        symbol = element.strip()
        if symbol.isdigit():
            raise ElectronConfigError(
                f"Got the numeric string {element!r}. To specify a neutral "
                "atom by atomic number, pass it as an int, not a string; "
                "ion charges are written as e.g. 'Fe^2+', not 'Fe 2'."
            )

        try:
            formula = parseFormula(symbol)
        except FormulaParseError as exc:
            # A lowercase symbol never parses; suggest the correct casing.
            for known in ELEMENT_SYMBOLS:
                if symbol.lower() == known.lower():
                    raise ElectronConfigError(
                        f"Unknown element symbol {element!r}. Element "
                        f"symbols are case-sensitive: '{known}'."
                    ) from exc
            raise ElectronConfigError(
                f"Cannot parse species {element!r}: {exc}"
            ) from exc

        if len(formula.elements) != 1:
            names = ", ".join(sorted(formula.elements))
            raise ElectronConfigError(
                f"Electron configurations are only defined for single atoms "
                f"and simple ions, but {element!r} contains the elements: "
                f"{names}."
            )
        (symbol, count), = formula.elements.items()
        if count != 1:
            raise ElectronConfigError(
                f"Electron configurations are only defined for single atoms "
                f"and simple ions, but {element!r} contains {count} {symbol} "
                "atoms."
            )

        if symbol not in ELEMENT_SYMBOLS:
            # Suggest the properly capitalised symbol when only the case
            # differs.
            casingHint = ""
            for known in ELEMENT_SYMBOLS:
                if known.lower() == symbol.lower():
                    casingHint = (
                        f" Element symbols are case-sensitive: '{known}'."
                    )
                    break
            raise ElectronConfigError(
                f"Unknown element symbol {element!r}.{casingHint}"
            )

        return ELEMENT_SYMBOLS[symbol], formula.charge

    raise ElectronConfigError(
        "Element must be an atomic number (int) or a species string, got "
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


def _removalSequence() -> list[int]:
    """
    Indices into ``_FILL_ORDER`` giving the order in which cations lose
    electrons (first removed first).

    The Aufbau sequence falls into period groups, each starting at an
    ``ns`` subshell (``1s`` / ``2s 2p`` / ``3s 3p`` / ``4s 3d 4p`` /
    ``5s 4d 5p`` / ``6s 4f 5d 6p`` / ``7s 5f 6d 7p``).  Ions are stripped
    group by group from the outside in, and within a group by descending
    principal quantum number, then descending angular momentum.  This
    empties ``ns`` before ``(n-1)d`` for transition metals and keeps the
    ``4f``/``5f`` valence electrons ahead of the ``(n+1)p`` core (Eu^3+ is
    ``[Xe]4f^6``, not ``5p^5 4f^7``).
    """

    groups: list[list[int]] = []
    for index, (_n, l, _capacity) in enumerate(_FILL_ORDER):
        if l == "s":
            groups.append([index])
        else:
            groups[-1].append(index)

    sequence: list[int] = []
    for group in reversed(groups):
        sequence.extend(
            sorted(
                group,
                key=lambda index: (
                    -_FILL_ORDER[index][0],
                    -"spdf".index(_FILL_ORDER[index][1]),
                ),
            )
        )
    return sequence


def _ionCounts(
    neutralCounts: list[int], atomicNumber: int, charge: int
) -> list[int]:
    """
    Adjust a neutral atom's subshell counts for an ion charge.

    Cations lose electrons in ``_removalSequence`` order (outermost period
    group first, ``ns`` before ``(n-1)d``, ``nf`` before the ``(n+1)p``
    core).  Anions gain electrons in Aufbau order, into the first subshells
    with free capacity.

    Fails hard if electrons would have to be removed that the atom does not
    have, or added beyond the capacity of the known subshells (would
    otherwise indicate a bug here, not bad user input).
    """

    counts = list(neutralCounts)
    electronCount = sum(counts)

    if charge > 0:
        if charge > electronCount:
            raise ElectronConfigError(
                f"Cannot remove {charge} electrons from atomic number "
                f"{atomicNumber}: it only has {electronCount}."
            )

        remaining = charge
        for index in _removalSequence():
            if remaining <= 0:
                break
            removed = min(counts[index], remaining)
            counts[index] -= removed
            remaining -= removed

        if remaining != 0:
            raise ElectronConfigError(
                f"Internal error: could not remove {charge} electrons from "
                f"atomic number {atomicNumber} ({remaining} left over)."
            )

    elif charge < 0:
        total = electronCount - charge
        capacity = sum(cap for _n, _l, cap in _FILL_ORDER)
        if total > capacity:
            raise ElectronConfigError(
                f"Cannot add {-charge} electrons to atomic number "
                f"{atomicNumber}: the known subshells only hold {capacity} "
                f"in total, but {total} would be needed."
            )

        remaining = -charge
        for index, (_n, _l, cap) in enumerate(_FILL_ORDER):
            if remaining <= 0:
                break
            free = cap - counts[index]
            added = min(free, remaining)
            counts[index] += added
            remaining -= added

        if remaining != 0:
            raise ElectronConfigError(
                f"Internal error: could not place {-charge} extra electrons "
                f"on atomic number {atomicNumber} ({remaining} left over)."
            )

    return counts


# =============================================================
# Public API
# =============================================================


def electronConfiguration(element) -> str:
    """
    Ground-state electron configuration of a neutral atom or simple ion.

    Args:
        element: The species to configure:

            - an atomic number (``int``, 1..118) for the neutral atom;
            - an element symbol (``"Fe"``, case-sensitive) for the neutral
              atom;
            - an ion string in the package's charge notation (``"Fe^2+"``,
              ``"Fe^{3+}"``, ``"Cl-"``) for a simple ion.

    Returns:
        The configuration as a string in filling order with caret
        superscripts, e.g. ``"1s^2 2s^2 2p^6"`` for neon.  Subshells left
        empty by ground-state exceptions (e.g. palladium's 5s) or fully
        stripped by ionisation (e.g. the 4s of Fe^3+) are omitted; a bare
        nucleus with no electrons left (``"H^+"``) yields ``""``.

    Raises:
        ElectronConfigError: if ``element`` is not an int in 1..118 or a
            parseable single-element species string, if the element is
            unknown, or if the charge asks for more electrons than can be
            removed from / added to the atom.

    Examples:
        >>> electronConfiguration("Ne")
        '1s^2 2s^2 2p^6'
        >>> electronConfiguration(26)
        '1s^2 2s^2 2p^6 3s^2 3p^6 4s^2 3d^6'
        >>> electronConfiguration("Cr")
        '1s^2 2s^2 2p^6 3s^2 3p^6 4s^1 3d^5'
        >>> electronConfiguration("Fe^3+")
        '1s^2 2s^2 2p^6 3s^2 3p^6 3d^5'
        >>> electronConfiguration("Cl-")
        '1s^2 2s^2 2p^6 3s^2 3p^6'
    """

    atomicNumber, charge = _resolveSpecies(element)
    neutralCounts = _groundStateCounts(atomicNumber)
    counts = _ionCounts(neutralCounts, atomicNumber, charge)

    parts = [
        f"{n}{l}^{count}"
        for (n, l, _capacity), count in zip(_FILL_ORDER, counts)
        if count > 0
    ]

    return " ".join(parts)
