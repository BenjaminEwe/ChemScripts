"""
LewisStructures.py — build and draw Lewis structures (ASCII).

Constructs the Lewis structure of a main-group species from its formula
string (``ICl2^-``, ``SO4^2-``, ``HNO3``, ``XeF4``, ...) and renders it as
an ASCII drawing with lone pairs, bond orders, formal charges and a
summary of the electron bookkeeping.

Algorithm (the textbook one, e.g. OpenStax Chemistry 2e ch. 8):

1. Count total valence electrons from the periodic-table group numbers,
   adjusted for the charge.
2. Choose a skeleton: one central atom (the least electronegative
   non-hydrogen element) bonded to all terminal atoms.  Hydrogen is never
   central; in polyatomic species with several non-hydrogen elements
   (oxyacids such as ``HNO3`` or ``H2SO4``) the hydrogens attach to the
   most electronegative terminal atoms that still have bonding capacity,
   with any leftovers going on the central atom (``CH3Cl``).
3. Place single bonds, complete terminal octets, put the remainder on the
   central atom.
4. If the central atom is short of an octet, convert terminal lone pairs
   into additional bonds (skipped for the electron-deficient group 1/2/13
   metals such as Be and B).
5. For a period-3+ central atom, reduce a positive formal charge by
   converting more terminal lone pairs into double bonds (``SO4^2-``,
   ``ClO4^-``).
6. Verify octets (H: 2, period 2: 8, period 3+: expanded octets allowed),
   verify that the formal charges sum to the net charge, and report a
   note when resonance placements exist.

Everything fails hard with a descriptive error on species that cannot be
drawn this way (odd electron counts, chain topologies like ``H2O2`` or
``N2O``, transition metals, octet violations, ...).  ``drawLewisStructure``
raises ``LewisStructureError``; the printing front-end
``printLewisStructure`` never raises for such species and instead prints
a short friendly note.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .ChemFormula import FormulaInfo, parseFormula
from .DatabaseLoader import loadJsonDatabase

__all__ = [
    "LewisStructureError",
    "LewisAtom",
    "LewisStructure",
    "drawLewisStructure",
    "printLewisStructure",
]


# =============================================================
# Errors
# =============================================================

class LewisStructureError(ValueError):
    """Raised when a Lewis structure cannot be built for a species."""


# =============================================================
# Databases
# =============================================================

def _buildValenceEntry(key: str, definition: dict) -> dict:
    if "valence" not in definition or "period" not in definition:
        raise ValueError(
            f"Element '{key}' in the valence-electron database needs both "
            "'valence' and 'period'."
        )
    valence, period = definition["valence"], definition["period"]
    if not isinstance(valence, int) or not 1 <= valence <= 8:
        raise ValueError(
            f"Element '{key}' has invalid valence electron count "
            f"{valence!r}; must be an integer 1-8."
        )
    if not isinstance(period, int) or not 1 <= period <= 7:
        raise ValueError(
            f"Element '{key}' has invalid period {period!r}; must be an "
            "integer 1-7."
        )
    return {"valence": valence, "period": period}


def _buildElectronegativity(key: str, definition: dict) -> float:
    value = definition.get("electronegativity")
    if not isinstance(value, (int, float)) or not 0.5 <= value <= 4.5:
        raise ValueError(
            f"Element '{key}' has invalid electronegativity {value!r}; "
            "must be a number between 0.5 and 4.5."
        )
    return float(value)


_VALENCE_DB_PATH = Path(__file__).parent / "ValenceElectrons.json"
_EN_DB_PATH = Path(__file__).parent / "Electronegativities.json"

VALENCE_ELECTRONS: dict[str, dict[str, int]] = loadJsonDatabase(
    None,
    defaultFilePath=_VALENCE_DB_PATH,
    label="valence-electron entry",
    buildEntry=_buildValenceEntry,
)
ELECTRONEGATIVITIES: dict[str, float] = loadJsonDatabase(
    None,
    defaultFilePath=_EN_DB_PATH,
    label="electronegativity entry",
    buildEntry=_buildElectronegativity,
)


# =============================================================
# Data model
# =============================================================

@dataclass(frozen=True)
class LewisAtom:
    """One atom of a Lewis structure.

    Attributes:
        symbol:       element symbol.
        valence:      valence electron count used for the atom (the
                      periodic-table group number, or the per-call
                      override).
        lonePairs:    number of lone pairs on the atom.
        formalCharge: formal charge of the atom.
        parent:       index of the atom this one is bonded to toward the
                      central atom (``None`` for the central atom or a
                      single-atom species).
        bondOrder:    order of the bond to the parent (0 for the central
                      atom of a polyatomic species).
    """

    symbol: str
    valence: int
    lonePairs: int
    formalCharge: int
    parent: int | None
    bondOrder: int


@dataclass(frozen=True)
class LewisStructure:
    """A constructed Lewis structure.

    ``atoms[0]`` is the central atom (for polyatomic species), or the
    only/first atom for single atoms and diatomic species.  Every other
    atom stores its ``parent`` index and the ``bondOrder`` to it, so the
    full connectivity is recoverable from ``atoms`` alone.
    """

    formula: str
    charge: int
    totalValenceElectrons: int
    atoms: tuple[LewisAtom, ...]
    notes: tuple[str, ...]

    # ---- derived properties -------------------------------

    @property
    def centralAtom(self) -> str | None:
        """Symbol of the central atom, or ``None`` for a single atom."""
        if len(self.atoms) == 1:
            return None
        return self.atoms[0].symbol

    def bondsTo(self, atomIndex: int) -> list[tuple[int, int]]:
        """``[(otherIndex, order), ...]`` for every bond of one atom."""
        result: list[tuple[int, int]] = []
        for i, atom in enumerate(self.atoms):
            if atom.parent == atomIndex:
                result.append((i, atom.bondOrder))
            elif i == atomIndex and atom.parent is not None:
                result.append((atom.parent, atom.bondOrder))
        return result

    def bondOrderSum(self, atomIndex: int) -> int:
        """Sum of bond orders at one atom."""
        return sum(order for _, order in self.bondsTo(atomIndex))

    def electronCount(self, atomIndex: int) -> int:
        """Electrons 'owned' by one atom (lone pairs + half of bonds)."""
        atom = self.atoms[atomIndex]
        return 2 * atom.lonePairs + 2 * self.bondOrderSum(atomIndex)

    @property
    def vseprClass(self) -> str | None:
        """``AXmEn`` class of the central atom, or ``None`` if not applicable."""
        if len(self.atoms) < 3:
            return None
        bonded = len(self.bondsTo(0))
        lone = self.atoms[0].lonePairs
        return f"AX{bonded}E{lone}" if lone else f"AX{bonded}"

    @property
    def molecularGeometry(self) -> str | None:
        """VSEPR molecular geometry name, or ``None`` if not applicable."""
        classes = {
            "AX1": "linear",
            "AX1E1": "linear",
            "AX1E2": "linear",
            "AX1E3": "linear",
            "AX2": "linear",
            "AX3": "trigonal planar",
            "AX2E1": "bent",
            "AX4": "tetrahedral",
            "AX3E1": "trigonal pyramidal",
            "AX2E2": "bent",
            "AX5": "trigonal bipyramidal",
            "AX4E1": "seesaw",
            "AX3E2": "T-shaped",
            "AX2E3": "linear",
            "AX6": "octahedral",
            "AX5E1": "square pyramidal",
            "AX4E2": "square planar",
        }
        vsepr = self.vseprClass
        return classes.get(vsepr) if vsepr is not None else None

    # ---- rendering -----------------------------------------

    def toAscii(self) -> str:
        """Render the structure as an ASCII drawing plus a summary."""
        lines = _drawAscii(self)
        lines.append("")
        lines.extend(_summaryLines(self))
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.toAscii()


# =============================================================
# Structure construction
# =============================================================

def _valenceOf(symbol: str, overrides: dict[str, int] | None) -> dict[str, int]:
    if overrides and symbol in overrides:
        value = overrides[symbol]
        if not isinstance(value, int) or not 1 <= value <= 8:
            raise LewisStructureError(
                f"Valence override for '{symbol}' must be an integer 1-8, "
                f"got {value!r}."
            )
        entry = VALENCE_ELECTRONS.get(symbol)
        period = entry["period"] if entry else 3
        return {"valence": value, "period": period}
    entry = VALENCE_ELECTRONS.get(symbol)
    if entry is None:
        raise LewisStructureError(
            f"No valence-electron data for element '{symbol}': Lewis "
            "structures are implemented for main-group elements only."
        )
    return dict(entry)


def _electronegativityOf(symbol: str) -> float:
    value = ELECTRONEGATIVITIES.get(symbol)
    if value is None:
        raise LewisStructureError(
            f"No electronegativity data for element '{symbol}', so the "
            "central atom cannot be determined automatically."
        )
    return value


def _maxBondOrders(symbol: str) -> int:
    """Usual maximum bond orders for a terminal atom (octet-limited)."""
    return min(4, 8 - _valenceOf(symbol, None)["valence"])


class _BuildAtom:
    """Mutable atom record used while constructing the structure."""

    __slots__ = ("symbol", "valence", "period", "lonePairs", "parent", "bondOrder")

    def __init__(self, symbol: str, valence: int, period: int):
        self.symbol = symbol
        self.valence = valence
        self.period = period
        self.lonePairs = 0
        self.parent: int | None = None
        self.bondOrder = 0

def _formalChargeOf(valence: int, lonePairs: int, bondOrderSum: int) -> int:
    return valence - 2 * lonePairs - bondOrderSum


def _build(info: FormulaInfo, overrides: dict[str, int] | None) -> LewisStructure:
    elements = info.elements
    charge = info.charge

    if info.isElectron():
        raise LewisStructureError(
            "The free electron has no Lewis structure."
        )

    # Valence data per element.
    valenceData = {el: _valenceOf(el, overrides) for el in elements}
    totalValence = sum(
        data["valence"] * count for el, data in valenceData.items()
        for count in [elements[el]]
    ) - charge
    if totalValence < 0:
        raise LewisStructureError(
            f"Species '{info.formula}' has a negative valence-electron "
            "count; the charge exceeds the available valence electrons."
        )
    if totalValence % 2 == 1:
        raise LewisStructureError(
            f"Species '{info.formula}' has an odd number of valence "
            f"electrons ({totalValence}); odd-electron (radical) species "
            "are not supported."
        )

    atoms: list[_BuildAtom] = []

    # --------------------------------------------------------
    # Monatomic ion: lone ion with all electrons as lone pairs.
    # --------------------------------------------------------
    if sum(elements.values()) == 1:
        symbol = next(iter(elements))
        data = valenceData[symbol]
        atom = _BuildAtom(symbol, data["valence"], data["period"])
        atoms.append(atom)
        atom.lonePairs = totalValence // 2
        # A monatomic ion holds at most an octet (a duet for H/He).
        maxElectrons = 2 if data["period"] == 1 else 8
        if totalValence > maxElectrons:
            raise LewisStructureError(
                f"'{info.formula}' would place {totalValence} electrons on "
                f"'{symbol}', exceeding its maximum of {maxElectrons}."
            )
        return _finalize(info, atoms, totalValence, charge, [])

    # --------------------------------------------------------
    # Skeleton selection.
    # --------------------------------------------------------
    nonH = {el: n for el, n in elements.items() if el != "H"}
    hCount = elements.get("H", 0)

    if sum(elements.values()) == 2:
        # Diatomic: bond the two atoms; the less electronegative one is
        # laid out as the 'central' atom and stored first.
        symbols = [el for el in elements for _ in range(elements[el])]
        if symbols[0] == symbols[1]:
            centralIdx, terminalIdx = 0, 1
        else:
            en0 = _electronegativityOf(symbols[0])
            en1 = _electronegativityOf(symbols[1])
            centralIdx, terminalIdx = (
                (0, 1) if en0 <= en1 else (1, 0)
            )
        centralData = valenceData[symbols[centralIdx]]
        atoms.append(_BuildAtom(
            symbols[centralIdx], centralData["valence"], centralData["period"]
        ))
        terminalData = valenceData[symbols[terminalIdx]]
        atoms.append(_BuildAtom(
            symbols[terminalIdx], terminalData["valence"], terminalData["period"]
        ))
        atoms[1].parent = 0
        atoms[1].bondOrder = 1
        notes: list[str] = []
        _distributeElectrons(atoms, totalValence, charge, notes)
        return _finalize(info, atoms, totalValence, charge, notes)

    # Polyatomic.
    if not nonH:
        raise LewisStructureError(
            f"Species '{info.formula}' contains only hydrogen; a unique "
            "central atom cannot be determined."
        )
    if hCount and len(nonH) >= 2:
        # Where the hydrogens go is ambiguous from the formula alone
        # (CH2O: on the central C; H2SO4: on the terminal O).  Build both
        # candidate placements and keep the one with the smaller total
        # formal charge; a placement that cannot be built at all loses.
        attempts: list[tuple[int, int, LewisStructure]] = []
        firstError: LewisStructureError | None = None
        for order, strategy in enumerate(("terminalFirst", "centralFirst")):
            try:
                structure = _buildPolyatomic(
                    info, valenceData, elements, nonH, hCount,
                    totalValence, charge, strategy,
                )
            except LewisStructureError as error:
                if firstError is None:
                    firstError = error
                continue
            score = sum(abs(atom.formalCharge) for atom in structure.atoms)
            attempts.append((score, order, structure))
        if not attempts:
            assert firstError is not None
            raise firstError
        attempts.sort(key=lambda item: (item[0], item[1]))
        return attempts[0][2]
    return _buildPolyatomic(
        info, valenceData, elements, nonH, hCount, totalValence, charge,
        "centralOnly",
    )


def _buildPolyatomic(
    info: FormulaInfo,
    valenceData: dict[str, dict[str, int]],
    elements: dict[str, int],
    nonH: dict[str, int],
    hCount: int,
    totalValence: int,
    charge: int,
    hStrategy: str,
) -> LewisStructure:
    """Build a polyatomic Lewis structure with a given H-placement strategy.

    ``hStrategy`` is ``"centralOnly"`` (all H on the central atom, used
    when there is a single non-hydrogen element), ``"terminalFirst"``
    (H on the most electronegative terminal atoms first, leftovers on
    the central atom) or ``"centralFirst"`` (H on the central atom up to
    its bonding capacity first, then terminals).
    """
    if len(nonH) == 1:
        el, count = next(iter(nonH.items()))
        if count != 1:
            raise LewisStructureError(
                f"Species '{info.formula}' has {count} atoms of its only "
                "non-hydrogen element, so the bonding topology (e.g. a "
                "chain) cannot be determined from the formula alone; "
                "chain structures are not supported."
            )
        centralEl = el
    else:
        candidates = sorted(
            nonH,
            key=lambda el: (_electronegativityOf(el), el),
        )
        centralEl = candidates[0]
        if nonH[centralEl] != 1:
            raise LewisStructureError(
                f"Species '{info.formula}' has {nonH[centralEl]} atoms of "
                f"'{centralEl}' (the least electronegative element), so "
                "the bonding topology cannot be determined from the "
                "formula alone; chain structures are not supported."
            )
        tied = [
            el for el in candidates[1:]
            if _electronegativityOf(el) == _electronegativityOf(centralEl)
        ]
        if tied:
            raise LewisStructureError(
                f"Species '{info.formula}': electronegativities of "
                f"{centralEl} and {', '.join(tied)} are identical, so the "
                "central atom is ambiguous."
            )

    atoms: list[_BuildAtom] = []
    centralData = valenceData[centralEl]
    central = _BuildAtom(centralEl, centralData["valence"], centralData["period"])
    atoms.append(central)

    terminalEls = [el for el in elements if el != "H" and el != centralEl]
    terminalIndices: dict[str, list[int]] = {}
    for el in terminalEls:
        data = valenceData[el]
        indices = []
        for _ in range(elements[el]):
            atoms.append(_BuildAtom(el, data["valence"], data["period"]))
            indices.append(len(atoms) - 1)
            atoms[-1].parent = 0
            atoms[-1].bondOrder = 1
        terminalIndices[el] = indices

    def attachHydrogen(parentIndex: int) -> None:
        hData = valenceData["H"]
        atoms.append(_BuildAtom("H", hData["valence"], hData["period"]))
        atoms[-1].parent = parentIndex
        atoms[-1].bondOrder = 1

    remaining = hCount
    if hStrategy == "centralFirst":
        # Hydrogens on the central atom up to its usual bonding capacity
        # (CH2O: C holds 4 bonds, one already used by O).
        centralBonds = sum(elements[el] for el in terminalEls)
        capacity = max(0, min(4, 8 - central.valence) - centralBonds)
        for _ in range(min(remaining, capacity)):
            attachHydrogen(0)
            remaining -= 1
    if hStrategy != "centralOnly":
        # Hydrogens on the most electronegative terminal atoms that still
        # have bonding capacity (the O of oxyacids).
        for el in sorted(
            terminalEls,
            key=lambda el: (-_electronegativityOf(el), el),
        ):
            perAtom = max(0, _maxBondOrders(el) - 1)
            if perAtom == 0:
                continue
            for idx in terminalIndices[el]:
                for _ in range(min(perAtom, remaining)):
                    attachHydrogen(idx)
                    remaining -= 1
                if remaining == 0:
                    break
            if remaining == 0:
                break
    for _ in range(remaining):
        attachHydrogen(0)

    notes: list[str] = []
    _distributeElectrons(atoms, totalValence, charge, notes)
    return _finalize(info, atoms, totalValence, charge, notes)


def _distributeElectrons(
    atoms: list[_BuildAtom],
    totalValence: int,
    charge: int,
    notes: list[str],
) -> None:
    central = atoms[0]

    # Terminal lone pairs (octet rule); hydrogen takes none.  Each bond
    # is counted exactly once (from the child side); the lone-pair need
    # of an atom accounts for ALL bonds at that atom (parent + any H
    # children).
    used = 0
    for i, atom in enumerate(atoms[1:], start=1):
        fullOrderSum = _bondOrderSumAt(atoms, i)
        if atom.symbol == "H":
            atom.lonePairs = 0
        else:
            needed = 8 - 2 * fullOrderSum
            if needed < 0:
                raise LewisStructureError(
                    f"Terminal atom {i} ('{atom.symbol}') has "
                    f"{fullOrderSum} bond orders, more than its octet "
                    "allows."
                )
            atom.lonePairs = needed // 2
            used += needed
        used += 2 * atom.bondOrder

    remaining = totalValence - used
    if remaining < 0:
        raise LewisStructureError(
            "Not enough electrons to place single bonds and complete the "
            f"terminal octets of the species ({totalValence} valence "
            f"electrons, {used} needed); the skeleton cannot be drawn as "
            "a Lewis structure."
        )
    if remaining % 2 == 1:  # pragma: no cover - unreachable (even total)
        raise LewisStructureError("Internal error: odd electron remainder.")
    central.lonePairs = remaining // 2

    def orderSumOf(index: int) -> int:
        return _bondOrderSumAt(atoms, index)

    def centralElectrons() -> int:
        return 2 * central.lonePairs + 2 * orderSumOf(0)

    def centralFormalCharge() -> int:
        return _formalChargeOf(
            central.valence, central.lonePairs, orderSumOf(0)
        )

    # Octet repair: promote terminal lone pairs into bonds until the
    # central atom reaches its octet.  Skipped for the electron-deficient
    # group 1/2/13 metals (Be, B, Al, ...) and never applied to hydrogen.
    target = 2 if central.symbol == "H" else 8
    if central.valence > 3 and central.symbol != "H":
        while centralElectrons() < target:
            candidates = [
                (i, atom) for i, atom in enumerate(atoms)
                if atom.parent is not None
                and atom.symbol not in ("H",)
                and atom.lonePairs > 0
                and atom.bondOrder < 3
                and _bondOrderSumAt(atoms, i) < 3
            ]
            if not candidates:
                break
            _, atom = min(
                candidates,
                key=lambda item: (
                    _bondOrderSumAt(atoms, item[0]),
                    _electronegativityOf(item[1].symbol),
                    _hasHChild(atoms, item[0]),
                    item[0],
                ),
            )
            atom.lonePairs -= 1
            atom.bondOrder += 1

    # Formal-charge minimisation for a period-3+ central atom: keep
    # converting terminal lone pairs into double bonds while the central
    # formal charge is positive (SO4^2-, ClO4^-).  Fluorine and hydrogen
    # terminals never participate.
    if central.period >= 3:
        while centralFormalCharge() > 0:
            candidates = [
                (i, atom) for i, atom in enumerate(atoms)
                if atom.parent is not None
                and atom.symbol not in ("H", "F")
                and atom.lonePairs > 0
                and _bondOrderSumAt(atoms, i) < 3
            ]
            if not candidates:
                break
            _, atom = min(
                candidates,
                key=lambda item: (
                    _bondOrderSumAt(atoms, item[0]),
                    _electronegativityOf(item[1].symbol),
                    _hasHChild(atoms, item[0]),
                    item[0],
                ),
            )
            atom.lonePairs -= 1
            atom.bondOrder += 1

    # ---- verification --------------------------------------
    for i, atom in enumerate(atoms):
        electrons = 2 * atom.lonePairs + 2 * _bondOrderSumAt(atoms, i)
        if atom.symbol == "H" and electrons > 2:
            raise LewisStructureError(
                f"Hydrogen atom {i} would own {electrons} electrons; "
                "hydrogen can hold at most 2.  The species "
                f"'{atoms[0].symbol}-skeleton' cannot be drawn."
            )
        if atom.period == 2 and electrons > 8:
            raise LewisStructureError(
                f"Atom {i} ('{atom.symbol}') would own {electrons} "
                "electrons, exceeding its octet; period-2 atoms cannot be "
                "hypervalent, so the species cannot be drawn as proposed."
            )

    # ---- informational notes --------------------------------
    centralElectronCount = centralElectrons()
    if centralElectronCount > 8:
        notes.append(
            f"The central {central.symbol} atom is hypervalent "
            f"({centralElectronCount} electrons), which is allowed because "
            "it is in period "
            f"{central.period} or higher."
        )
    elif centralElectronCount < 8 and central.symbol != "H":
        if central.valence <= 3:
            notes.append(
                f"The central {central.symbol} atom is electron-deficient "
                f"({centralElectronCount} electrons), which is common for "
                "group 1/2/13 central atoms."
            )
        else:
            notes.append(
                f"The central {central.symbol} atom has only "
                f"{centralElectronCount} electrons (incomplete octet)."
            )

    # Resonance: same-element hydrogen-free terminals with different bond
    # orders mean the multiple bond(s) can be drawn in other positions.
    byElement: dict[str, list[int]] = {}
    for i, atom in enumerate(atoms):
        if atom.parent == 0 and not _hasHChild(atoms, i):
            byElement.setdefault(atom.symbol, []).append(i)
    for el, indices in byElement.items():
        orders = {_bondOrderSumAt(atoms, i) for i in indices}
        if len(orders) > 1:
            notes.append(
                f"Resonance: the multiple bond(s) among the {el} atoms can "
                "be placed in other equivalent positions; this drawing "
                "shows one resonance contributor."
            )
            break


def _bondOrderSumAt(atoms: list[_BuildAtom], index: int) -> int:
    total = 0
    for i, atom in enumerate(atoms):
        if atom.parent == index:
            total += atom.bondOrder
        elif i == index and atom.parent is not None:
            total += atom.bondOrder
    return total


def _hasHChild(atoms: list[_BuildAtom], index: int) -> bool:
    return any(
        atom.symbol == "H" and atom.parent == index for atom in atoms
    )


def _finalize(
    info: FormulaInfo,
    atoms: list[_BuildAtom],
    totalValence: int,
    charge: int,
    notes: list[str],
) -> LewisStructure:
    frozenAtoms = tuple(
        LewisAtom(
            symbol=atom.symbol,
            valence=atom.valence,
            lonePairs=atom.lonePairs,
            formalCharge=_formalChargeOf(
                atom.valence, atom.lonePairs, _bondOrderSumAt(atoms, i)
            ),
            parent=atom.parent,
            bondOrder=atom.bondOrder,
        )
        for i, atom in enumerate(atoms)
    )
    return LewisStructure(
        formula=info.formula,
        charge=charge,
        totalValenceElectrons=totalValence,
        atoms=frozenAtoms,
        notes=tuple(notes),
    )


def drawLewisStructure(
    species: str,
    *,
    valenceElectrons: dict[str, int] | None = None,
) -> LewisStructure:
    """
    Build the Lewis structure of a main-group species.

    Args:
        species: The species string, e.g. ``"ICl2^-"``, ``"SO4^2-"``,
            ``"HNO3"``, ``"XeF4"``.  Charges use the package caret
            notation.
        valenceElectrons: Optional per-element override of the valence
            electron count (for custom/exotic cases), e.g.
            ``{"I": 7}``.

    Returns:
        A ``LewisStructure``; render it with ``str(structure)`` or
        ``structure.toAscii()``.

    Raises:
        LewisStructureError: if no Lewis structure can be built
            (odd electrons, chain topology, transition metals, octet
            violations, ...).
        FormulaParseError: if the species string is malformed.
    """
    if not isinstance(species, str):
        raise LewisStructureError(
            f"Species must be a string, got {type(species).__name__}."
        )
    return _build(parseFormula(species), valenceElectrons)


def printLewisStructure(
    species: str,
    *,
    valenceElectrons: dict[str, int] | None = None,
) -> None:
    """
    Build the Lewis structure of ``species`` and print it.

    Unlike :func:`drawLewisStructure` this function never raises for an
    unsupported species: it prints a short, friendly note instead (e.g.
    that a species has odd unpaired electrons and is not supported).
    Malformed formula strings still raise ``FormulaParseError``.

    Args:
        species: The species string, e.g. ``"ICl2^-"``, ``"NO"``.
        valenceElectrons: Optional per-element override of the valence
            electron count (for custom/exotic cases).
    """
    try:
        structure = drawLewisStructure(species, valenceElectrons=valenceElectrons)
    except LewisStructureError as error:
        print(_unsupportedMessage(species, error))
        return
    print(structure)


def _unsupportedMessage(species: str, error: LewisStructureError) -> str:
    """Friendly one-liner for a species that cannot be drawn."""
    text = str(error)
    if "odd number of valence electrons" in text:
        return (
            f"'{species}' has odd (unpaired) electrons — a radical — "
            "which is not supported by this Lewis-structure drawer."
        )
    return f"Cannot draw a Lewis structure for '{species}': {text}"


# =============================================================
# ASCII rendering
# =============================================================

_SUPERSCRIPTS = {
    "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴",
    "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹",
    "+": "⁺", "-": "⁻",
}

_H_BOND_CHARS = {1: "-", 2: "=", 3: "≡"}
_V_BOND_CHARS = {1: "|", 2: "‖", 3: "⫼"}
_DIAG_BOND_CHARS = {1: "/", 2: "/", 3: "/"}  # order noted in the summary
_DIAG_BOND_CHARS_NW = {1: "\\", 2: "\\", 3: "\\"}

_H_BOND_LEN = 1
_V_BOND_LEN = 2
_DIAG_BOND_LEN = 2

# Direction assignment for the atoms bonded to the central atom, after
# sorting terminals so that higher bond orders get the horizontal slots.
_DIRECTIONS = {
    1: ["E"],
    2: ["W", "E"],
    3: ["W", "E", "N"],
    4: ["W", "E", "N", "S"],
    5: ["W", "E", "N", "S", "NE"],
    6: ["W", "E", "N", "S", "NE", "NW"],
}


def _superscriptCharge(charge: int) -> str:
    text = str(abs(charge)) if abs(charge) != 1 else ""
    return text + _SUPERSCRIPTS["+" if charge > 0 else "-"]


def _displaySymbol(atom: LewisAtom) -> str:
    if atom.formalCharge == 0:
        return atom.symbol
    return atom.symbol + _superscriptCharge(atom.formalCharge)


def _drawAscii(structure: LewisStructure) -> list[str]:
    canvas: dict[tuple[int, int], str] = {}

    central = structure.atoms[0]
    centralText = _displaySymbol(central)
    centralW = len(centralText)
    _put(canvas, 0, 0, centralText)

    if len(structure.atoms) == 1:
        _placeLonePairs(canvas, structure, 0, 0, 0, centralW, [], 1)
        return _renderCanvas(canvas)

    # Atoms bonded directly to the central atom: non-hydrogen terminals
    # first (higher bond order towards the horizontal slots), then any
    # hydrogen terminals.
    childIndices = [
        i for i, atom in enumerate(structure.atoms) if atom.parent == 0
    ]
    nonH = [i for i in childIndices if structure.atoms[i].symbol != "H"]
    hydrogens = [i for i in childIndices if structure.atoms[i].symbol == "H"]
    nonH.sort(key=lambda i: (-structure.atoms[i].bondOrder, i))
    ordered = nonH + hydrogens

    directions = _DIRECTIONS.get(len(ordered))
    if directions is None:
        raise LewisStructureError(
            f"Cannot draw '{structure.formula}': {len(ordered)} atoms "
            "around the central atom exceed the 6-direction ASCII layout."
        )

    for index, direction in zip(ordered, directions):
        _drawBranch(canvas, structure, index, direction, 0, 0, centralW)

    # Lone pairs of the central atom itself, avoiding its bond directions.
    _placeLonePairs(canvas, structure, 0, 0, 0, centralW, directions, 1)

    return _renderCanvas(canvas)


def _put(canvas: dict[tuple[int, int], str], row: int, col: int, text: str) -> None:
    for offset, ch in enumerate(text):
        canvas[(row, col + offset)] = ch


def _drawBranch(
    canvas: dict[tuple[int, int], str],
    structure: LewisStructure,
    atomIndex: int,
    direction: str,
    anchorRow: int,
    anchorCol: int,
    anchorW: int,
) -> None:
    """Draw one atom bonded at ``anchor`` plus any H atoms beyond it."""
    atom = structure.atoms[atomIndex]
    text = _displaySymbol(atom)
    width = len(text)
    usedSides = []

    if direction == "E":
        bondCol = anchorCol + anchorW
        _put(canvas, anchorRow, bondCol, _H_BOND_CHARS[atom.bondOrder])
        row, col = anchorRow, bondCol + _H_BOND_LEN
        usedSides = ["W"]
        hDirection = "E"
    elif direction == "W":
        bondCol = anchorCol - _H_BOND_LEN
        _put(canvas, anchorRow, bondCol, _H_BOND_CHARS[atom.bondOrder])
        row, col = anchorRow, bondCol - width
        usedSides = ["E"]
        hDirection = "W"
    elif direction in ("N", "S"):
        step = -1 if direction == "N" else 1
        bondCol = anchorCol + (anchorW - 1) // 2
        for i in range(1, _V_BOND_LEN + 1):
            _put(canvas, anchorRow + step * i, bondCol, _V_BOND_CHARS[atom.bondOrder])
        row = anchorRow + step * (_V_BOND_LEN + 1)
        col = bondCol - (width - 1) // 2
        usedSides = ["S" if direction == "N" else "N"]
        hDirection = direction
    else:  # NE / NW diagonal
        goingNE = direction == "NE"
        chars = _DIAG_BOND_CHARS if goingNE else _DIAG_BOND_CHARS_NW
        colStep = 1 if goingNE else -1
        for i in range(1, _DIAG_BOND_LEN + 1):
            _put(canvas, 
                anchorRow - i,
                anchorCol + colStep * (anchorW + i - 1) if goingNE
                else anchorCol - i,
                chars[atom.bondOrder],
            )
        row = anchorRow - _DIAG_BOND_LEN - 1
        col = (
            anchorCol + anchorW + _DIAG_BOND_LEN + 1 - 1
            if goingNE
            else anchorCol - _DIAG_BOND_LEN - width
        )
        usedSides = ["SW" if goingNE else "SE"]
        hDirection = direction

    _put(canvas, row, col, text)
    usedSides = list(usedSides)

    # Lone pairs: a terminal keeps its octet slots free of bond sides.
    _placeLonePairs(canvas, structure, atomIndex, row, col, width, usedSides, 1)

    # Hydrogen atoms attached to this terminal, continuing outward.
    hChildren = [
        i for i, a in enumerate(structure.atoms)
        if a.parent == atomIndex and a.symbol == "H"
    ]
    for hIndex in hChildren:
        hAtom = structure.atoms[hIndex]
        usedSides.append(hDirection)
        if hDirection == "E":
            bondCol = col + width
            _put(canvas, row, bondCol, _H_BOND_CHARS[hAtom.bondOrder])
            col = bondCol + _H_BOND_LEN
        elif hDirection == "W":
            bondCol = col - _H_BOND_LEN
            _put(canvas, row, bondCol, _H_BOND_CHARS[hAtom.bondOrder])
            col = bondCol - 1
        elif hDirection == "N":
            bondCol = col + (width - 1) // 2
            for i in range(1, _V_BOND_LEN + 1):
                _put(canvas, row - i, bondCol, _V_BOND_CHARS[hAtom.bondOrder])
            row = row - _V_BOND_LEN - 1
        elif hDirection == "S":
            bondCol = col + (width - 1) // 2
            for i in range(1, _V_BOND_LEN + 1):
                _put(canvas, row + i, bondCol, _V_BOND_CHARS[hAtom.bondOrder])
            row = row + _V_BOND_LEN + 1
        elif hDirection in ("NE", "NW"):
            goingNE = hDirection == "NE"
            colStep = 1 if goingNE else -1
            for i in range(1, _DIAG_BOND_LEN + 1):
                _put(canvas, 
                    row - i,
                    col + colStep * (width + i - 1) if goingNE else col - i,
                    "/" if goingNE else "\\",
                )
            row = row - _DIAG_BOND_LEN - 1
            col = (
                col + width + _DIAG_BOND_LEN if goingNE
                else col - _DIAG_BOND_LEN - 1
            )
        _put(canvas, row, col, "H")


def _placeLonePairs(
    canvas: dict[tuple[int, int], str],
    structure: LewisStructure,
    atomIndex: int,
    row: int,
    col: int,
    width: int,
    usedSides: list[str],
    count: int,
) -> None:
    """Place ``count`` lone pairs of the atom into free surrounding slots."""
    atom = structure.atoms[atomIndex]

    if atomIndex == 0 and len(structure.atoms) > 1:
        # Central atom: prefer free orthogonal sides, then diagonals,
        # stacking outward when a side is reused.
        preferences = ["N", "S", "W", "E", "NE", "NW", "SE", "SW"]
    elif atomIndex == 0:
        preferences = ["W", "N", "S", "E", "NW", "NE", "SW", "SE"]
    else:
        # Terminal atom: outward side first, then perpendicular sides,
        # then diagonals.
        preferences = ["N", "S", "W", "E", "NE", "NW", "SE", "SW"]

    slots: list[tuple[str, int, int]] = []  # (side, dr, dc)

    def slotFor(side: str, stack: int) -> tuple[int, int]:
        if side == "W":
            return (row, col - 3 - 3 * stack)
        if side == "E":
            return (row, col + width + 1 + 3 * stack)
        if side == "N":
            return (row - 1 - stack, col + (width - 1) // 2)
        if side == "S":
            return (row + 1 + stack, col + (width - 1) // 2)
        if side == "NW":
            return (row - 1, col - 3 - 3 * stack)
        if side == "NE":
            return (row - 1, col + width + 1 + 3 * stack)
        if side == "SW":
            return (row + 1, col - 3 - 3 * stack)
        if side == "SE":
            return (row + 1, col + width + 1 + 3 * stack)
        raise LewisStructureError(f"Internal error: unknown side '{side}'.")

    available = [side for side in preferences if side not in usedSides]
    if not available:
        available = ["N", "S", "W", "E", "NE", "NW", "SE", "SW"]

    orthogonal = [s for s in available if s in ("N", "S", "W", "E")]
    diagonal = [s for s in available if s not in ("N", "S", "W", "E")]

    # Assignment order: cycle the first non-empty group, stacking outward
    # on reuse; diagonals only serve when no orthogonal side is free.
    group = orthogonal or diagonal or available
    assignment: list[str] = []
    while len(assignment) < atom.lonePairs:
        assignment.append(group[len(assignment) % len(group)])

    counters: dict[str, int] = {}
    for side in assignment:
        stack = counters.get(side, 0)
        counters[side] = stack + 1
        dotRow, dotCol = slotFor(side, stack)
        _put(canvas, dotRow, dotCol, "..")


def _renderCanvas(canvas: dict[tuple[int, int], str]) -> list[str]:
    if not canvas:
        return []
    minRow = min(r for r, _ in canvas)
    maxRow = max(r for r, _ in canvas)
    minCol = min(c for _, c in canvas)
    maxCol = max(c for _, c in canvas)
    lines = []
    for r in range(minRow, maxRow + 1):
        line = "".join(
            canvas.get((r, c), " ") for c in range(minCol, maxCol + 1)
        )
        lines.append(line.rstrip())
    return lines


# =============================================================
# Summary
# =============================================================

def _summaryLines(structure: LewisStructure) -> list[str]:
    lines: list[str] = []

    # Valence-electron breakdown.
    from collections import Counter
    elementCounts = Counter(atom.symbol for atom in structure.atoms)
    seen: set[str] = set()
    terms = []
    for atom in structure.atoms:
        if atom.symbol in seen:
            continue
        seen.add(atom.symbol)
        count = elementCounts[atom.symbol]
        valence = next(
            a.valence for a in structure.atoms if a.symbol == atom.symbol
        )
        terms.append(
            f"{valence} ({atom.symbol})"
            if count == 1
            else f"{count}×{valence} ({atom.symbol})"
        )
    breakdown = " + ".join(terms)
    chargeNote = (
        f" {'+' if structure.charge > 0 else '−'} {abs(structure.charge)} "
        "(for the "
        f"{'+' if structure.charge > 0 else '−'}{abs(structure.charge)} "
        "charge)"
        if structure.charge != 0
        else ""
    )
    lines.append(
        f"Valence electrons: {structure.totalValenceElectrons} = "
        f"{breakdown}{chargeNote}"
    )

    # Bonds.
    bondCounter: Counter = Counter()
    for i, atom in enumerate(structure.atoms):
        if atom.parent is None:
            continue
        pair = "–".join(
            sorted((structure.atoms[i].symbol, structure.atoms[atom.parent].symbol))
        )
        bondCounter[(pair, atom.bondOrder)] += 1
    orderNames = {1: "single", 2: "double", 3: "triple"}
    bondParts = [
        f"{pair} ×{count} ({orderNames.get(order, 'order ' + str(order))})"
        if count > 1
        else f"{pair} ({orderNames.get(order, 'order ' + str(order))})"
        for (pair, order), count in sorted(bondCounter.items())
    ]
    lines.append(
        "Bonds: " + ", ".join(bondParts) if bondParts else "Bonds: none"
    )

    # Lone pairs.
    lpParts = []
    seen = set()
    for atom in structure.atoms:
        if atom.symbol in seen:
            continue
        seen.add(atom.symbol)
        pairs = {a.lonePairs for a in structure.atoms if a.symbol == atom.symbol}
        lpParts.append(
            f"{atom.symbol}: {sorted(pairs)[0]}"
            if len(pairs) == 1
            else f"{atom.symbol}: {sorted(pairs)}"
        )
    lines.append("Lone pairs: " + ", ".join(lpParts))

    # Formal charges.
    fcCounter: Counter = Counter()
    for atom in structure.atoms:
        fcCounter[(atom.symbol, atom.formalCharge)] += 1
    fcParts = []
    seen = set()
    for atom in structure.atoms:
        if atom.symbol in seen:
            continue
        seen.add(atom.symbol)
        values = sorted(
            fc for (sym, fc), count in fcCounter.items() if sym == atom.symbol
        )
        parts = []
        for value in values:
            count = fcCounter[(atom.symbol, value)]
            text = f"{value:+d}" if value else "0"
            parts.append(f"{text} (×{count})" if count > 1 else text)
        fcParts.append(f"{atom.symbol}: " + ", ".join(parts))
    chargeText = (
        f" (sum {structure.charge:+d} = net charge)" if structure.charge else ""
    )
    if not chargeText and all(
        atom.formalCharge == 0 for atom in structure.atoms
    ):
        chargeText = " (all zero)"
    lines.append(
        "Formal charges: " + ", ".join(fcParts) + chargeText
    )

    # VSEPR class.
    vsepr = structure.vseprClass
    if vsepr is not None:
        geometry = structure.molecularGeometry
        suffix = f" → {geometry}" if geometry else ""
        lines.append(f"Shape: {vsepr}{suffix}")

    for note in structure.notes:
        lines.append(f"Note: {note}")

    return lines
