"""
CoordinationComplex.py - crystal-field theory helpers for transition-metal
coordination complexes (OpenStax Chemistry 2e, Chapter 19).

Given a transition metal, its oxidation state (or the complex charge) and a
set of ligands, this module determines:

* the d-electron count of the metal,
* whether the complex is high-spin or low-spin (octahedral d4-d7; forced
  high-spin for tetrahedral, forced low-spin for square planar),
* the orbital occupation (t2g/eg, e/t2, or square-planar levels),
* the number of unpaired electrons and the spin-only magnetic moment,
* and renders an ASCII crystal-field splitting diagram showing where the
  electrons sit.

Ligands are looked up (case-insensitively, by name or alias) in
`Ligands.json`, which stores each ligand's position on the spectrochemical
series (numeric rank), denticity and charge. Metals are looked up in
`TransitionMetals.json` (symbol -> group/period); the d-electron count is
computed as `group - oxidationState`.

Custom ligands and metals can be created for the current session with
`createCustomLigand` and `createCustomMetal`.
"""

import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal


# =============================================================
# Constants and data structures
# =============================================================

#: Ligands with a spectrochemical rank at or above this value are treated
#: as strong field (NH3 and stronger). NH3 is borderline in practice.
STRONG_FIELD_THRESHOLD = 7.0

Geometry = Literal["octahedral", "tetrahedral", "squarePlanar"]

#: Orbitals in the "energy order" used for high-spin filling of each
#: geometry, with the degenerate groups (filled Hund-style, pair before
#: moving on) for low-spin filling.
_GEOMETRY_INFO: dict[str, dict] = {
    "octahedral": {
        "coordinationNumber": 6,
        # t2g (dxy, dxz, dyz) below the gap, eg (dz2, dx2-y2) above it.
        "order": ["dxy", "dxz", "dyz", "dz2", "dx2-y2"],
        "groups": [[0, 1, 2], [3, 4]],
        "lowerLabel": "t2g",
        "upperLabel": "eg",
        "gapLabel": "Δo",
        "lowerBoxLabels": ["dxy", "dxz", "dyz"],
        "upperBoxLabels": ["dz2", "dx2-y2"],
    },
    "tetrahedral": {
        "coordinationNumber": 4,
        # e (dz2, dx2-y2) below the gap, t2 (dxy, dxz, dyz) above it.
        "order": ["dz2", "dx2-y2", "dxy", "dxz", "dyz"],
        "groups": [[0, 1], [2, 3, 4]],
        "lowerLabel": "e",
        "upperLabel": "t2",
        "gapLabel": "Δt",
        "lowerBoxLabels": ["dz2", "dx2-y2"],
        "upperBoxLabels": ["dxy", "dxz", "dyz"],
    },
    "squarePlanar": {
        "coordinationNumber": 4,
        # Increasing energy: dxz/dyz < dz2 < dxy < dx2-y2.
        "order": ["dxz", "dyz", "dz2", "dxy", "dx2-y2"],
        "groups": [[0, 1], [2], [3], [4]],
        "lowerLabel": None,
        "upperLabel": None,
        "gapLabel": None,
        "lowerBoxLabels": [],
        "upperBoxLabels": [],
    },
}


@dataclass(frozen=True)
class Ligand:
    """A ligand with its spectrochemical-series rank, denticity and charge."""

    name: str
    displayName: str
    fieldStrength: float
    denticity: int
    charge: int
    isCustom: bool = False


@dataclass(frozen=True)
class TransitionMetal:
    """A transition metal identified by periodic-table group (d-block)."""

    symbol: str
    name: str
    group: int
    period: int | None = None
    isCustom: bool = False


@dataclass(frozen=True)
class SpinAnalysis:
    """Full crystal-field analysis of one coordination complex."""

    complexFormula: str
    metalSymbol: str
    metalName: str
    oxidationState: int
    dElectronCount: int
    ligandSummary: str
    isStrongField: bool
    geometry: Geometry
    coordinationNumber: int
    spinState: str
    #: electrons per orbital, in the geometry's energy order (low -> high)
    occupation: list[int] = field(compare=False)
    #: orbital labels, same order as `occupation`
    orbitalLabels: list[str] = field(compare=False)
    lowerLabel: str | None = None
    upperLabel: str | None = None
    lowerElectrons: int = 0
    upperElectrons: int = 0
    unpairedElectrons: int = 0
    magneticMomentBM: float = 0.0
    diagram: str = ""
    explanation: str = ""

    def __str__(self) -> str:
        strongWeak = "strong" if self.isStrongField else "weak"
        lines = [
            f"Complex:         {self.complexFormula}",
            (
                f"Metal:           {self.metalSymbol} ({self.metalName}), "
                f"oxidation state {self.oxidationState:+d}, d"
                f"{self.dElectronCount}"
            ),
            f"Ligands:         {self.ligandSummary} ({strongWeak} field)",
            (
                f"Geometry:        {self.geometry} "
                f"(coordination number {self.coordinationNumber})"
            ),
            f"Spin state:      {self.spinState}",
            f"Occupation:      {self.occupationSummary()}",
            f"Unpaired e-:     {self.unpairedElectrons}",
            f"Spin-only mu:    {self.magneticMomentBM:.2f} BM",
            "",
            self.diagram,
            "",
            self.explanation,
        ]
        return "\n".join(lines)

    def occupationSummary(self) -> str:
        """Short occupation string, e.g. 't2g^6 eg^0'."""
        info = _GEOMETRY_INFO[self.geometry]
        if self.geometry == "squarePlanar":
            counts: dict[str, int] = {}
            for label, occ in zip(self.orbitalLabels, self.occupation):
                counts[label] = counts.get(label, 0) + occ
            return "  ".join(
                f"{label}^{counts[label]}"
                for label in _GEOMETRY_INFO["squarePlanar"]["order"]
            )
        return (
            f"{info['lowerLabel']}^{self.lowerElectrons} "
            f"{info['upperLabel']}^{self.upperElectrons}"
        )


# =============================================================
# Database loaders
# =============================================================

def loadLigandDatabase(
    filePath: str | Path | None = None,
) -> dict[str, Ligand]:
    """
    Load ligand definitions from a JSON file.

    Defaults to `Ligands.json` in the same directory as this module.
    Returns a mapping of canonical ligand name -> Ligand. Aliases are
    resolved through the module-level `ligandAliases` map, which this
    function (re)builds.
    """

    if filePath is None:
        filePath = Path(__file__).parent / "Ligands.json"

    filePath = Path(filePath)

    if not filePath.is_file():
        raise FileNotFoundError(f"Ligand database not found: {filePath}")

    with filePath.open("r", encoding="utf-8") as file:
        rawDatabase = json.load(file)

    if not isinstance(rawDatabase, dict):
        raise ValueError("Ligand database must be a JSON object.")

    database: dict[str, Ligand] = {}
    aliasMap: dict[str, str] = {}

    for ligandName, definition in rawDatabase.items():

        key = ligandName.strip()

        if not key:
            raise ValueError("Ligand names cannot be empty.")

        if key in database:
            raise ValueError(f"Duplicate ligand: {key}")

        if not isinstance(definition, dict):
            raise ValueError(f"Invalid definition for ligand '{key}'.")

        displayName = definition.get("displayName", key)
        fieldStrength = definition.get("fieldStrength")
        denticity = definition.get("denticity")
        charge = definition.get("charge")

        if (
            not isinstance(fieldStrength, (int, float))
            or isinstance(fieldStrength, bool)
            or not math.isfinite(fieldStrength)
            or fieldStrength <= 0.0
        ):
            raise ValueError(
                f"Ligand '{key}' requires a positive finite "
                "fieldStrength (spectrochemical rank)."
            )

        if (
            not isinstance(denticity, int)
            or isinstance(denticity, bool)
            or denticity < 1
        ):
            raise ValueError(
                f"Ligand '{key}' requires an integer denticity >= 1."
            )

        if not isinstance(charge, int) or isinstance(charge, bool):
            raise ValueError(f"Ligand '{key}' requires an integer charge.")

        database[key] = Ligand(
            name=key,
            displayName=displayName,
            fieldStrength=float(fieldStrength),
            denticity=denticity,
            charge=charge,
        )

        aliasMap[key.lower()] = key
        for alias in definition.get("aliases", []):
            if not isinstance(alias, str) or not alias.strip():
                raise ValueError(
                    f"Ligand '{key}' has an invalid alias: {alias!r}."
                )
            aliasKey = alias.strip().lower()
            if aliasKey in aliasMap and aliasMap[aliasKey] != key:
                raise ValueError(
                    f"Alias '{aliasKey}' is used by both "
                    f"'{aliasMap[aliasKey]}' and '{key}'."
                )
            aliasMap[aliasKey] = key

    # Rebuild the module-level alias map (this loader may be pointed at a
    # custom database file).
    ligandAliases.clear()
    ligandAliases.update(aliasMap)

    return database


def loadMetalDatabase(
    filePath: str | Path | None = None,
) -> dict[str, TransitionMetal]:
    """
    Load transition-metal definitions from a JSON file.

    Defaults to `TransitionMetals.json` in the same directory as this
    module. Returns a mapping of metal symbol -> TransitionMetal.
    """

    if filePath is None:
        filePath = Path(__file__).parent / "TransitionMetals.json"

    filePath = Path(filePath)

    if not filePath.is_file():
        raise FileNotFoundError(f"Metal database not found: {filePath}")

    with filePath.open("r", encoding="utf-8") as file:
        rawDatabase = json.load(file)

    if not isinstance(rawDatabase, dict):
        raise ValueError("Metal database must be a JSON object.")

    database: dict[str, TransitionMetal] = {}

    for symbol, definition in rawDatabase.items():

        key = symbol.strip()

        if not key:
            raise ValueError("Metal symbols cannot be empty.")

        if key in database:
            raise ValueError(f"Duplicate metal: {key}")

        if not isinstance(definition, dict):
            raise ValueError(f"Invalid definition for metal '{key}'.")

        name = definition.get("name")
        group = definition.get("group")
        period = definition.get("period")

        if not isinstance(name, str) or not name:
            raise ValueError(f"Metal '{key}' requires a name.")

        if (
            not isinstance(group, int)
            or isinstance(group, bool)
            or not 3 <= group <= 12
        ):
            raise ValueError(
                f"Metal '{key}' requires a d-block group between 3 and 12."
            )

        if period is not None and (
            not isinstance(period, int) or isinstance(period, bool)
        ):
            raise ValueError(f"Metal '{key}' has an invalid period.")

        database[key] = TransitionMetal(
            symbol=key, name=name, group=group, period=period
        )

    return database


# Load the default databases once when the module is imported.
ligandAliases: dict[str, str] = {}
knownLigands: dict[str, Ligand] = loadLigandDatabase()
knownMetals: dict[str, TransitionMetal] = loadMetalDatabase()


# =============================================================
# Custom species
# =============================================================

def createCustomLigand(
    name: str,
    fieldStrength: float,
    denticity: int,
    charge: int,
    displayName: str | None = None,
) -> Ligand:
    """
    Create and register a ligand for use during this Python session.

    `fieldStrength` is a rank on the spectrochemical series: values at or
    above `STRONG_FIELD_THRESHOLD` (7.0, i.e. NH3 and stronger) are treated
    as strong field. Registering makes the ligand resolvable by name
    (case-insensitively) in `analyzeComplex` and related functions.
    """

    if not isinstance(name, str) or not name.strip():
        raise ValueError("Ligand name must be a non-empty string.")

    key = name.strip()

    if key.lower() in ligandAliases:
        raise ValueError(f"Ligand already exists: {key}")

    if (
        not isinstance(fieldStrength, (int, float))
        or isinstance(fieldStrength, bool)
        or not math.isfinite(fieldStrength)
        or fieldStrength <= 0.0
    ):
        raise ValueError("fieldStrength must be a positive finite number.")

    if (
        not isinstance(denticity, int)
        or isinstance(denticity, bool)
        or denticity < 1
    ):
        raise ValueError("denticity must be an integer >= 1.")

    if not isinstance(charge, int) or isinstance(charge, bool):
        raise ValueError("charge must be an integer.")

    ligand = Ligand(
        name=key,
        displayName=displayName if displayName else key,
        fieldStrength=float(fieldStrength),
        denticity=denticity,
        charge=charge,
        isCustom=True,
    )

    knownLigands[key] = ligand
    ligandAliases[key.lower()] = key

    return ligand


def createCustomMetal(
    symbol: str,
    group: int,
    name: str | None = None,
    period: int | None = None,
) -> TransitionMetal:
    """
    Create and register a transition metal for use during this Python
    session. `group` is the d-block periodic-table group (3-12); the
    d-electron count is computed as `group - oxidationState`.
    """

    if not isinstance(symbol, str) or not symbol.strip():
        raise ValueError("Metal symbol must be a non-empty string.")

    key = symbol.strip()

    if key in knownMetals or key.lower() in (
        existing.lower() for existing in knownMetals
    ):
        raise ValueError(f"Metal already exists: {key}")

    if (
        not isinstance(group, int)
        or isinstance(group, bool)
        or not 3 <= group <= 12
    ):
        raise ValueError("group must be an integer between 3 and 12.")

    if period is not None and (
        not isinstance(period, int) or isinstance(period, bool) or period < 1
    ):
        raise ValueError("period must be a positive integer or None.")

    metal = TransitionMetal(
        symbol=key,
        name=name if name else key,
        group=group,
        period=period,
        isCustom=True,
    )

    knownMetals[key] = metal

    return metal


# =============================================================
# Lookups
# =============================================================

def getLigand(ligand: str | Ligand) -> Ligand:
    """Resolve a ligand name/alias (case-insensitive) or pass through a
    Ligand instance."""

    if isinstance(ligand, Ligand):
        return ligand

    if not isinstance(ligand, str):
        raise ValueError(
            f"Ligand must be a string or Ligand, got {type(ligand).__name__}."
        )

    key = ligand.strip().lower()

    if key not in ligandAliases:
        known = ", ".join(sorted(knownLigands))
        raise ValueError(
            f"Unknown ligand: '{ligand}'. Known ligands: {known}. "
            "Use createCustomLigand to define a new one."
        )

    return knownLigands[ligandAliases[key]]


def getMetal(metal: str | TransitionMetal) -> TransitionMetal:
    """Resolve a metal symbol (case-insensitive) or pass through a
    TransitionMetal instance."""

    if isinstance(metal, TransitionMetal):
        return metal

    if not isinstance(metal, str):
        raise ValueError(
            f"Metal must be a string or TransitionMetal, "
            f"got {type(metal).__name__}."
        )

    for symbol, definition in knownMetals.items():
        if symbol.lower() == metal.strip().lower():
            return definition

    known = ", ".join(sorted(knownMetals))
    raise ValueError(
        f"Unknown metal: '{metal}'. Known metals: {known}. "
        "Use createCustomMetal to define a new one."
    )


def dElectronCount(metal: str | TransitionMetal, oxidationState: int) -> int:
    """
    d-electron count of a metal ion: `group - oxidationState`.

    Raises a descriptive ValueError for non-integer oxidation states or
    d counts outside 0-10.
    """

    metalDef = getMetal(metal)

    if (
        not isinstance(oxidationState, int)
        or isinstance(oxidationState, bool)
    ):
        raise ValueError(
            f"Oxidation state must be an integer, got {oxidationState!r}."
        )

    count = metalDef.group - oxidationState

    if not 0 <= count <= 10:
        raise ValueError(
            f"Invalid d-electron count for {metalDef.symbol}"
            f"(+{oxidationState}): group {metalDef.group} - "
            f"{oxidationState} = d{count}. The oxidation state must give "
            "a d count between 0 and 10."
        )

    return count


def spectrochemicalSeries() -> list[str]:
    """All known ligand names ordered from weakest to strongest field."""

    return [
        ligand.name
        for ligand in sorted(
            knownLigands.values(), key=lambda lig: lig.fieldStrength
        )
    ]


def _parseLigandSpec(
    ligandSpec: "str | Ligand | tuple | list",
) -> list[tuple[Ligand, int]]:
    """
    Normalize a ligand specification into a list of (Ligand, count) pairs.

    Accepted forms:
      * a single ligand name or Ligand instance ("en"),
      * a list of names/Ligands (["NH3", "F-"]),
      * a list of (name | Ligand, count) tuples ([("CN-", 6)]),
      * any mix of the two (["H2O", ("CN-", 2)]).
    """

    if isinstance(ligandSpec, (str, Ligand)):
        ligandSpec = [ligandSpec]

    if not isinstance(ligandSpec, (list, tuple)) or not ligandSpec:
        raise ValueError(
            "Ligand specification must be a non-empty ligand name, "
            "Ligand, or a list of names/Ligands/(ligand, count) tuples."
        )

    parsed: list[tuple[Ligand, int]] = []

    for item in ligandSpec:

        if isinstance(item, tuple):
            if len(item) != 2:
                raise ValueError(
                    f"Each ligand tuple must be (ligand, count), got {item!r}."
                )
            ligandDef, count = item
        else:
            ligandDef, count = item, 1

        ligandDef = getLigand(ligandDef)

        if (
            not isinstance(count, int)
            or isinstance(count, bool)
            or count < 1
        ):
            raise ValueError(
                f"Ligand count for '{ligandDef.name}' must be an "
                f"integer >= 1, got {count!r}."
            )

        parsed.append((ligandDef, count))

    # Merge repeated ligands (["NH3", "NH3"] == [("NH3", 2)]), keeping
    # first-seen order.
    merged: list[tuple[Ligand, int]] = []
    indexByName: dict[str, int] = {}
    for ligandDef, count in parsed:
        if ligandDef.name in indexByName:
            existingIndex = indexByName[ligandDef.name]
            existingLigand, existingCount = merged[existingIndex]
            merged[existingIndex] = (existingLigand, existingCount + count)
        else:
            indexByName[ligandDef.name] = len(merged)
            merged.append((ligandDef, count))

    return merged


def _complexFormula(
    metalSymbol: str, parsedLigands: list[tuple[Ligand, int]], charge: int | None
) -> str:
    """Build a formula string such as '[Fe(CN-)6]^4-'."""

    inner = "".join(
        f"({ligand.name})" + (str(count) if count > 1 else "")
        for ligand, count in parsedLigands
    )

    chargeStr = ""
    if charge is not None and charge != 0:
        if abs(charge) == 1:
            chargeStr = "^+" if charge > 0 else "^-"
        else:
            chargeStr = f"^{abs(charge)}{'+' if charge > 0 else '-'}"

    return f"[{metalSymbol}{inner}]{chargeStr}"


# =============================================================
# Orbital filling
# =============================================================

def _fillHighSpin(n: int) -> list[int]:
    """
    Hund-rule filling across all five d orbitals (weak field): every
    orbital gets one electron before any pairing; pairing then starts at
    the lowest orbital.
    """

    if not 0 <= n <= 10:
        raise ValueError(f"d-electron count must be 0-10, got {n}.")

    occupation = [0] * 5

    for i in range(5):
        if n > 0:
            occupation[i] += 1
            n -= 1

    for i in range(5):
        if n > 0 and occupation[i] == 1:
            occupation[i] += 1
            n -= 1

    if n != 0:  # pragma: no cover - defensive, cannot happen for n <= 10
        raise ValueError(f"Internal error filling d{n} high-spin.")

    return occupation


def _fillLowSpin(n: int, groups: list[list[int]]) -> list[int]:
    """
    Strong-field filling: each degenerate group is filled Hund-style and
    fully (paired) before any electron enters the next, higher group.
    """

    if not 0 <= n <= 10:
        raise ValueError(f"d-electron count must be 0-10, got {n}.")

    occupation = [0] * 5

    for group in groups:
        for i in group:
            if n > 0:
                occupation[i] += 1
                n -= 1
        for i in group:
            if n > 0 and occupation[i] == 1:
                occupation[i] += 1
                n -= 1

    if n != 0:  # pragma: no cover - defensive, cannot happen for n <= 10
        raise ValueError(f"Internal error filling d{n} low-spin.")

    return occupation


# =============================================================
# ASCII crystal-field diagram
# =============================================================

_ELECTRON_SYMBOLS = {0: "", 1: "↑", 2: "↑↓"}


def _orbitalBoxes(occupations: list[int]) -> list[str]:
    """Render a row of orbital boxes as [top, middle, bottom] lines."""

    boxWidth = 7
    gap = "   "

    top = gap.join("┌" + "─" * boxWidth + "┐" for _ in occupations)
    middle = gap.join(
        "│" + _ELECTRON_SYMBOLS[occ].center(boxWidth) + "│"
        for occ in occupations
    )
    bottom = gap.join("└" + "─" * boxWidth + "┘" for _ in occupations)

    return [top, middle, bottom]


def _labelsLine(labels: list[str], firstBoxOffset: int) -> str:
    """Center each orbital label under its box."""

    boxWidth = 9  # 7 inner + 2 walls
    gap = "   "
    pieces = [label.center(boxWidth) for label in labels]
    return " " * firstBoxOffset + gap.join(pieces)


def _twoLevelDiagram(
    lowerOcc: list[int],
    upperOcc: list[int],
    lowerLabel: str,
    upperLabel: str,
    lowerBoxLabels: list[str],
    upperBoxLabels: list[str],
    gapLabel: str,
) -> str:
    """Classic two-level crystal-field diagram (octahedral/tetrahedral)."""

    gapLine = "─" * 46 + f"  {gapLabel}"
    upperIndent = 10
    lowerIndent = 4

    lines: list[str] = []

    upperBoxes = _orbitalBoxes(upperOcc)
    for line in upperBoxes:
        lines.append(" " * upperIndent + line)
    lines.append(_labelsLine(upperBoxLabels, upperIndent + 1))

    lines.append(gapLine)

    lowerBoxes = _orbitalBoxes(lowerOcc)
    for line in lowerBoxes:
        lines.append(" " * lowerIndent + line)
    lines.append(_labelsLine(lowerBoxLabels, lowerIndent + 1))

    # Row labels (eg/t2g etc.) at the left of each level.
    result = lines[:]
    result[0] = f"{upperLabel:>4}" + result[0][4:]
    lowerRowIndex = 5  # 3 upper box lines + upper label line + gap line
    result[lowerRowIndex] = f"{lowerLabel:>4}" + result[lowerRowIndex][4:]

    return "\n".join(result)


def _squarePlanarDiagram(occupation: list[int], labels: list[str]) -> str:
    """Ladder diagram: five single-orbital levels, highest energy on top."""

    lines = ["  dx2-y2 is highest in energy; dxz/dyz lowest:", ""]

    for index in range(4, -1, -1):
        top, middle, bottom = _orbitalBoxes([occupation[index]])
        lines.append("      " + top + f"   {labels[index]}")
        lines.append("      " + middle)
        lines.append("      " + bottom)
        if index > 0:
            lines.append("        ┆")

    return "\n".join(lines)


def _buildDiagram(analysisParts: dict) -> str:
    geometry = analysisParts["geometry"]
    occupation = analysisParts["occupation"]
    info = _GEOMETRY_INFO[geometry]

    if geometry == "squarePlanar":
        body = _squarePlanarDiagram(occupation, info["order"])
    else:
        if geometry == "octahedral":
            lowerOcc, upperOcc = occupation[:3], occupation[3:]
        else:  # tetrahedral: e (2 orbitals) below, t2 (3 orbitals) above
            lowerOcc, upperOcc = occupation[:2], occupation[2:]

        body = _twoLevelDiagram(
            lowerOcc,
            upperOcc,
            info["lowerLabel"],
            info["upperLabel"],
            info["lowerBoxLabels"],
            info["upperBoxLabels"],
            info["gapLabel"],
        )

    # Self-describing title: formula, spin state, geometry and d count.
    title = (
        f"{analysisParts['complexFormula']} "
        f"({analysisParts['spinState']}, "
        f"{geometry}, d{analysisParts['dElectronCount']})"
    )

    return title + "\n\n" + body


# =============================================================
# Main analysis
# =============================================================

def oxidationStateFromCharge(
    metal: str | TransitionMetal,
    ligands: "str | Ligand | tuple | list",
    charge: int,
) -> int:
    """
    Oxidation state of the metal in a complex with the given overall
    charge: `charge - sum(ligand charges * counts)`.

    Example: [Fe(CN)6]^4- -> 4 - 6*(-1) = +2.
    """

    if not isinstance(charge, int) or isinstance(charge, bool):
        raise ValueError(f"Complex charge must be an integer, got {charge!r}.")

    metalDef = getMetal(metal)
    parsedLigands = _parseLigandSpec(ligands)

    ligandChargeTotal = sum(ligand.charge * count for ligand, count in parsedLigands)

    return charge - ligandChargeTotal


def analyzeComplex(
    metal: str | TransitionMetal,
    ligands: "str | Ligand | tuple | list",
    *,
    charge: int | None = None,
    oxidationState: int | None = None,
    geometry: Geometry | None = None,
) -> SpinAnalysis:
    """
    Analyze a coordination complex: d-electron count, high-/low-spin state,
    orbital occupation, unpaired electrons, magnetic moment and an ASCII
    crystal-field diagram.

    Parameters
    ----------
    metal:
        Metal symbol (case-insensitive) from `TransitionMetals.json`, or a
        TransitionMetal instance (see `createCustomMetal`).
    ligands:
        A ligand name/Ligand, or a list mixing names/Ligands and
        (ligand, count) tuples. Names/aliases resolve against
        `Ligands.json` (case-insensitive); see `createCustomLigand`.
        For mixed-ligand complexes, the field strength of the strongest
        ligand present decides strong vs. weak field.
    charge:
        Overall charge of the complex (e.g. 4 for [Fe(CN)6]^4-). Exactly
        one of `charge` / `oxidationState` must be given; if both are
        given they must be consistent.
    oxidationState:
        Oxidation state of the metal instead of the complex charge.
    geometry:
        'octahedral', 'tetrahedral' or 'squarePlanar'. If omitted, the
        geometry is inferred from the coordination number (6 -> octahedral,
        4 -> tetrahedral).
    """

    metalDef = getMetal(metal)
    parsedLigands = _parseLigandSpec(ligands)

    # ---- oxidation state -------------------------------------------
    ligandChargeTotal = sum(
        ligand.charge * count for ligand, count in parsedLigands
    )

    if charge is None and oxidationState is None:
        raise ValueError(
            "Provide either the overall complex charge or the metal "
            "oxidation state."
        )

    if charge is not None:
        if not isinstance(charge, int) or isinstance(charge, bool):
            raise ValueError(
                f"Complex charge must be an integer, got {charge!r}."
            )
        derivedOxidationState = charge - ligandChargeTotal
        if oxidationState is not None:
            if oxidationState != derivedOxidationState:
                raise ValueError(
                    f"Inconsistent inputs: charge {charge} implies "
                    f"oxidation state {derivedOxidationState:+d}, but "
                    f"{oxidationState:+d} was given."
                )
        oxidationState = derivedOxidationState

    if (
        not isinstance(oxidationState, int)
        or isinstance(oxidationState, bool)
    ):
        raise ValueError(
            f"Oxidation state must be an integer, got {oxidationState!r}."
        )

    # ---- d-electron count ------------------------------------------
    dCount = dElectronCount(metalDef, oxidationState)

    # ---- geometry ---------------------------------------------------
    if geometry is not None and geometry not in _GEOMETRY_INFO:
        valid = ", ".join(sorted(_GEOMETRY_INFO))
        raise ValueError(
            f"Unknown geometry: '{geometry}'. Valid geometries: {valid}."
        )

    coordinationNumber = sum(
        ligand.denticity * count for ligand, count in parsedLigands
    )

    if geometry is None:
        if coordinationNumber == 6:
            geometry = "octahedral"
        elif coordinationNumber == 4:
            geometry = "tetrahedral"
        else:
            raise ValueError(
                f"Cannot infer a geometry for coordination number "
                f"{coordinationNumber}. Pass geometry explicitly "
                "('octahedral', 'tetrahedral' or 'squarePlanar')."
            )

    requiredCn = _GEOMETRY_INFO[geometry]["coordinationNumber"]
    if coordinationNumber != requiredCn:
        raise ValueError(
            f"{geometry} complexes require coordination number "
            f"{requiredCn}, but the given ligands give "
            f"{coordinationNumber}."
        )

    # ---- field strength and spin state ------------------------------
    isStrongField = any(
        ligand.fieldStrength >= STRONG_FIELD_THRESHOLD
        for ligand, _ in parsedLigands
    )
    strongWeak = "strong" if isStrongField else "weak"

    info = _GEOMETRY_INFO[geometry]

    if geometry == "octahedral" and 4 <= dCount <= 7:
        if isStrongField:
            occupation = _fillLowSpin(dCount, info["groups"])
            spinState = "low-spin"
            explanation = (
                f"Strong-field ligands give a large splitting "
                f"(Δo > pairing energy), so electrons pair in the "
                f"t2g orbitals before occupying eg: low-spin d{dCount}."
            )
        else:
            occupation = _fillHighSpin(dCount)
            spinState = "high-spin"
            explanation = (
                f"Weak-field ligands give a small splitting "
                f"(Δo < pairing energy), so electrons occupy the eg "
                f"orbitals before pairing: high-spin d{dCount}."
            )
    elif geometry == "tetrahedral":
        occupation = _fillHighSpin(dCount)
        spinState = "high-spin (forced)"
        explanation = (
            "Tetrahedral splitting (Δt ≈ 4/9 Δo) is always smaller than "
            "the pairing energy, so tetrahedral complexes are high-spin "
            "regardless of ligand field strength."
        )
    elif geometry == "squarePlanar":
        occupation = _fillLowSpin(dCount, info["groups"])
        spinState = "low-spin (forced)"
        explanation = (
            "Square-planar splitting is large (it can be viewed as the "
            "octahedral case with the axial ligands removed), so "
            "electrons pair in the lower orbitals. d8 square-planar "
            "complexes (e.g. [Ni(CN)4]^2-) are diamagnetic."
        )
    else:
        # Octahedral d0-d3 and d8-d10: same filling either way.
        occupation = _fillHighSpin(dCount)
        spinState = "not applicable (same filling for strong and weak field)"
        explanation = (
            f"For octahedral d{dCount} complexes the crystal-field filling "
            "is the same for strong- and weak-field ligands, so there is "
            "no high-/low-spin distinction."
        )

    unpaired = occupation.count(1)
    magneticMoment = math.sqrt(unpaired * (unpaired + 2))

    ligandSummary = " + ".join(
        f"{count} x {ligand.name}" for ligand, count in parsedLigands
    )

    analysisParts = {
        "geometry": geometry,
        "occupation": occupation,
        "complexFormula": _complexFormula(metalDef.symbol, parsedLigands, charge),
        "spinState": spinState,
        "dElectronCount": dCount,
    }

    analysis = SpinAnalysis(
        complexFormula=_complexFormula(
            metalDef.symbol, parsedLigands, charge
        ),
        metalSymbol=metalDef.symbol,
        metalName=metalDef.name,
        oxidationState=oxidationState,
        dElectronCount=dCount,
        ligandSummary=ligandSummary,
        isStrongField=isStrongField,
        geometry=geometry,
        coordinationNumber=coordinationNumber,
        spinState=spinState,
        occupation=occupation,
        orbitalLabels=list(info["order"]),
        lowerLabel=info["lowerLabel"],
        upperLabel=info["upperLabel"],
        lowerElectrons=(
            sum(occupation[:3]) if geometry == "octahedral"
            else sum(occupation[:2]) if geometry == "tetrahedral"
            else 0
        ),
        upperElectrons=(
            sum(occupation[3:]) if geometry == "octahedral"
            else sum(occupation[2:]) if geometry == "tetrahedral"
            else 0
        ),
        unpairedElectrons=unpaired,
        magneticMomentBM=magneticMoment,
        diagram=_buildDiagram(analysisParts),
        explanation=explanation,
    )

    return analysis
