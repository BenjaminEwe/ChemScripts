"""
Name-to-structure tools for organic chemistry (``chemscripts.OrganicStructures``).

Converts IUPAC (and many common) organic compound names — "propane",
"2-chloropropane", "1-bromo-3-chlorohexane", "benzoic acid", ... — into
molecule objects, SMILES, molecular formulas and structure drawings.

Under the hood, names are parsed by OPSIN (the Open Parser for
Systematic IUPAC Nomenclature, called through ``py2opsin``, which needs
a Java runtime) and the resulting molecules are handled and drawn with
RDKit. Because OPSIN implements the full IUPAC grammar, this module
covers every family in the organic chapters of OpenStax Chemistry 2e
(alkanes, alkenes, alkynes, aromatics, alcohols/ethers,
aldehydes/ketones, carboxylic acids/esters, amines/amides) without any
family-specific code: new functional groups only need OPSIN to know
their name, which it already does.

Drawings
--------
``drawStructure(name)`` returns a ``StructureDrawing`` whose notebook
representation is a rendered 2D structure (PNG), so a bare
``drawStructure("2-chloropropane")`` in a Jupyter cell shows the
molecule. It also offers ``.ascii()`` (a skeletal terminal drawing
rasterized from the RDKit 2D coordinates), ``.svg()``, ``.png()`` and
``.save(path)`` (extension decides PNG vs SVG).

Requires the optional dependencies ``py2opsin`` (and Java) and ``rdkit``.

Public API
----------
parseNameToMol(name) -> rdkit.Chem.Mol
nameToSmiles(name) -> str
nameToFormula(name) -> str
drawStructure(name) -> StructureDrawing
structureToAscii(name) -> str
StructureDrawing, NameParseError
"""

from __future__ import annotations

import math
import os
import tempfile
import time
import warnings

from py2opsin import py2opsin
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

__all__ = [
    "NameParseError",
    "StructureDrawing",
    "drawStructure",
    "nameToFormula",
    "nameToSmiles",
    "parseNameToMol",
    "structureToAscii",
]


class NameParseError(ValueError):
    """Raised when a compound name cannot be parsed into a molecule."""


# --------------------------------------------------------------------------
# Name parsing (OPSIN)
# --------------------------------------------------------------------------


def _opsinToSmiles(name: str) -> str:
    """Run OPSIN on a single name, returning '' when it cannot parse it.

    py2opsin feeds the name to the OPSIN JVM through a temp file whose
    default name is fixed, so on Windows the file is briefly locked by
    the JVM and by on-access virus scanners and concurrent/rapid calls
    collide. Each call therefore gets its own temp file, and transient
    OSError failures (mostly temp-file cleanup) are retried a few times
    before failing hard.
    """
    lastError: Exception | None = None
    for attempt in range(3):
        with tempfile.TemporaryDirectory(
            prefix="py2opsin_", ignore_cleanup_errors=True
        ) as tempDir:
            tempFpath = os.path.join(tempDir, "input.txt")
            try:
                with warnings.catch_warnings():
                    # py2opsin already reports OPSIN's diagnostics as a
                    # RuntimeWarning; we surface them ourselves through
                    # NameParseError instead.
                    warnings.simplefilter("ignore")
                    result = py2opsin(name, tmp_fpath=tempFpath)
                return (result or "").strip()
            except (OSError, TypeError) as error:
                # TypeError covers py2opsin's handling of a failed JVM run
                # (its warning handler concatenates the exception into the
                # message, raising TypeError); with fixed call arguments it
                # can only mean a transient subprocess failure.
                lastError = error
                time.sleep(0.1 * (attempt + 1))
    raise OSError(
        f"py2opsin failed to run OPSIN on {name!r} after 3 attempts; "
        f"last error: {lastError!r}"
    ) from lastError


def parseNameToMol(name: str) -> Chem.Mol:
    """
    Parse a compound name into an RDKit molecule with 2D depiction coordinates.

    Parameters
    ----------
    name : str
        An IUPAC name (or a widely recognized common name) of an organic
        compound, e.g. ``"2-chloropropane"``, ``"hexane-2,4-diol"`` or
        ``"benzoic acid"``.

    Returns
    -------
    rdkit.Chem.Mol
        The parsed molecule, with a computed 2D conformer ready for drawing.

    Raises
    ------
    TypeError
        If ``name`` is not a string.
    NameParseError
        If the name cannot be parsed.
    """
    if not isinstance(name, str):
        raise TypeError(f"Compound name must be a string, got {type(name).__name__}")
    cleaned = name.strip()
    if not cleaned:
        raise NameParseError("Compound name is empty")

    smiles = _opsinToSmiles(cleaned)
    if not smiles:
        raise NameParseError(
            f"OPSIN could not parse {name!r}. Check the compound name for typos."
        )
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise NameParseError(
            f"OPSIN produced the SMILES {smiles!r} for {name!r}, "
            "but RDKit could not build a molecule from it"
        )
    AllChem.Compute2DCoords(mol)
    return mol


def nameToSmiles(name: str) -> str:
    """
    Parse a compound name and return its canonical SMILES string.

    Examples
    --------
    >>> nameToSmiles("propane")
    'CCC'
    >>> nameToSmiles("2-methylpropane")
    'CC(C)C'
    """
    return Chem.MolToSmiles(parseNameToMol(name))


def nameToFormula(name: str) -> str:
    """
    Parse a compound name and return its molecular formula (Hill notation).

    Examples
    --------
    >>> nameToFormula("propane")
    'C3H8'
    >>> nameToFormula("1-bromo-3-chlorohexane")
    'C6H12BrCl'
    """
    return rdMolDescriptors.CalcMolFormula(parseNameToMol(name))


# --------------------------------------------------------------------------
# ASCII skeletal renderer
# --------------------------------------------------------------------------

# Character cells are roughly twice as tall as they are wide, so the two
# axes are scaled independently: the row scale is larger, which keeps the
# ±30° zig-zag bonds of a carbon chain sloping like real diagonals
# instead of collapsing into flat dashes.
_COL_SCALE = 2.2
_ROW_SCALE = 3.0
_HORIZONTAL_TOLERANCE = 0.25   # |slope| below this is drawn as a flat '-'
_VERTICAL_TOLERANCE = 3.0      # |slope| above this is drawn as '|'
_DOUBLE_BOND_GAP = 1.5         # perpendicular gap (in cells) for the
                               # second line of a double/triple bond


def _symbolFor(atom: Chem.Atom) -> str:
    """Label text for an atom. Every atom is labeled: unlike a printed
    skeletal formula, unlabeled vertices are hard to read in monospace."""
    return atom.GetSymbol()


def _plot(grid, col: int, row: int, char: str) -> None:
    if 0 <= row < len(grid) and 0 <= col < len(grid[row]) and grid[row][col] == " ":
        grid[row][col] = char


def _stamp(grid, col: int, row: int, text: str) -> None:
    """Write ``text`` starting at ``col``, overwriting whatever is there."""
    if not 0 <= row < len(grid):
        return
    for offset, char in enumerate(text):
        if 0 <= col + offset < len(grid[row]):
            grid[row][col + offset] = char


def _drawSegment(grid, c0: float, r0: float, c1: float, r1: float) -> None:
    """Rasterize one bond between two cell positions into ``grid``."""
    dc, dr = c1 - c0, r1 - r0
    slope = abs(dr / dc) if abs(dc) > 1e-9 else float("inf")
    if slope <= _HORIZONTAL_TOLERANCE:
        row = round((r0 + r1) / 2)
        for col in range(round(min(c0, c1)), round(max(c0, c1)) + 1):
            _plot(grid, col, row, "-")
        return
    if slope >= _VERTICAL_TOLERANCE:
        col = round((c0 + c1) / 2)
        for row in range(round(min(r0, r1)), round(max(r0, r1)) + 1):
            _plot(grid, col, row, "|")
        return
    # Diagonal bond: integer DDA over the dominant axis keeps the line
    # connected (one character per step, no rounding jitter).
    c0, r0, c1, r1 = round(c0), round(r0), round(c1), round(r1)
    dc, dr = c1 - c0, r1 - r0
    steps = max(1, max(abs(dc), abs(dr)))
    char = "\\" if (dc * dr) > 0 else "/"
    for i in range(steps + 1):
        t = i / steps
        _plot(grid, round(c0 + dc * t), round(r0 + dr * t), char)


def _doubleBondSide(mol: Chem.Mol, bond: Chem.Bond, cells) -> int:
    """
    Pick which side of a double bond the parallel line goes on: away from
    the neighbouring atoms (outer line for chain bonds, inner line for
    ring bonds, where the neighbours are on the ring-center side).
    """
    begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    others = [
        cells[nbr.GetIdx()]
        for aidx in (begin, end)
        for nbr in mol.GetAtomWithIdx(aidx).GetNeighbors()
        if nbr.GetIdx() not in (begin, end)
    ]
    c0, r0 = cells[begin]
    c1, r1 = cells[end]
    nx, ny = -(r1 - r0), c1 - c0
    length = math.hypot(nx, ny)
    if length < 1e-9 or not others:
        return 1
    nx, ny = nx / length, ny / length
    mid = ((c0 + c1) / 2, (r0 + r1) / 2)
    avg = (
        sum(p[0] for p in others) / len(others),
        sum(p[1] for p in others) / len(others),
    )
    return -1 if (avg[0] - mid[0]) * nx + (avg[1] - mid[1]) * ny > 0 else 1


def _molToAscii(mol: Chem.Mol) -> str:
    """Render a molecule with 2D coordinates as an ASCII skeletal drawing."""
    conf = mol.GetConformer()
    xs = [conf.GetAtomPosition(i).x for i in range(mol.GetNumAtoms())]
    ys = [conf.GetAtomPosition(i).y for i in range(mol.GetNumAtoms())]
    min_x, max_y = min(xs), max(ys)

    pad_col, pad_row = 5, 3
    width = int((max(xs) - min_x) * _COL_SCALE) + 2 * pad_col + 3
    height = int((max(ys) - min(ys)) * _ROW_SCALE) + 2 * pad_row
    grid = [[" "] * width for _ in range(height)]

    def toCell(point):
        return ((point.x - min_x) * _COL_SCALE + pad_col,
                (max_y - point.y) * _ROW_SCALE + pad_row)

    cells = [toCell(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]

    for bond in mol.GetBonds():
        c0, r0 = cells[bond.GetBeginAtomIdx()]
        c1, r1 = cells[bond.GetEndAtomIdx()]
        order = bond.GetBondTypeAsDouble()
        _drawSegment(grid, c0, r0, c1, r1)
        if order in (2.0, 3.0):
            nx, ny = -(r1 - r0), c1 - c0
            length = math.hypot(nx, ny) or 1.0
            nx, ny = nx / length, ny / length
            side = _doubleBondSide(mol, bond, cells)
            for factor in ([1] if order == 2.0 else [1, -1]):
                gap = _DOUBLE_BOND_GAP * factor * side
                _drawSegment(grid, c0 + nx * gap, r0 + ny * gap,
                             c1 + nx * gap, r1 + ny * gap)

    for atom in mol.GetAtoms():
        label = _symbolFor(atom)
        col, row = cells[atom.GetIdx()]
        start = round(col) - (len(label) - 1) // 2
        _stamp(grid, start, round(row), label)

    lines = ["".join(row).rstrip() for row in grid]
    while lines and not lines[0]:
        lines.pop(0)
    while lines and not lines[-1]:
        lines.pop()
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Drawing container (notebook-friendly)
# --------------------------------------------------------------------------


class StructureDrawing:
    """
    A rendered structure of a named compound.

    In Jupyter, a bare ``drawStructure("...")`` as the last statement of a
    cell displays the 2D structure inline (via ``_repr_png_``). Use
    ``.ascii()`` for a monospace terminal rendering, ``.svg()`` /
    ``.png()`` for the raw markup/bytes, and ``.save(path)`` to write a
    ``.png`` or ``.svg`` file.

    Attributes
    ----------
    name : str
        The name that was parsed.
    smiles : str
        Canonical SMILES of the molecule.
    formula : str
        Molecular formula (Hill notation).
    mol : rdkit.Chem.Mol
        The underlying RDKit molecule (with 2D coordinates).
    """

    def __init__(self, mol: Chem.Mol, name: str):
        self.name = name
        self.smiles = Chem.MolToSmiles(mol)
        self.formula = rdMolDescriptors.CalcMolFormula(mol)
        self._mol = mol

    def png(self, width: int = 400, height: int = 300) -> bytes:
        """Render the structure as PNG bytes."""
        drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, self._mol)
        drawer.FinishDrawing()
        # MolDraw2DCairo returns the PNG file contents directly as bytes
        return drawer.GetDrawingText()

    def svg(self, width: int = 400, height: int = 300) -> str:
        """Render the structure as an SVG string."""
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, self._mol)
        drawer.FinishDrawing()
        return drawer.GetDrawingText()

    def ascii(self) -> str:
        """Render the structure as an ASCII skeletal drawing (print it)."""
        return _molToAscii(self._mol)

    def save(self, path: str) -> str:
        """
        Save the drawing to ``path``. The extension decides the format:
        ``.svg`` writes SVG, anything else writes PNG.

        Returns the path that was written.
        """
        if str(path).lower().endswith(".svg"):
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(self.svg())
        else:
            with open(path, "wb") as handle:
                handle.write(self.png())
        return str(path)

    def _repr_png_(self) -> bytes | None:
        try:
            return self.png()
        except Exception:  # pragma: no cover - drawing backend failure
            return None

    def __str__(self) -> str:
        return self.ascii()

    def __repr__(self) -> str:
        return f"<StructureDrawing {self.formula} from {self.name!r}>"


def drawStructure(name: str) -> StructureDrawing:
    """
    Parse a compound name and build its structure drawing.

    In a Jupyter notebook the returned object displays the 2D structure
    inline when it is the last expression of a cell::

        from chemscripts import drawStructure
        drawStructure("1-bromo-3-chlorohexane")

    Parameters
    ----------
    name : str
        IUPAC or common name of the compound.

    Returns
    -------
    StructureDrawing
        Object with inline notebook rendering, plus ``.ascii()``,
        ``.svg()``, ``.png()`` and ``.save(path)``.

    Raises
    ------
    NameParseError
        If the name cannot be parsed.
    """
    mol = parseNameToMol(name)
    return StructureDrawing(mol, name.strip())


def structureToAscii(name: str) -> str:
    """
    Parse a compound name and return an ASCII skeletal drawing of it.

    Examples
    --------
    >>> print(structureToAscii("propane"))
        C
      /   \\
     C     C
    """
    return drawStructure(name).ascii()
