"""
Tests for OrganicStructures.py (organic chemistry chapters of OpenStax
Chemistry 2e, ch. 20-26).

Collected and run with pytest (`python -m pytest`). Name parsing goes
through OPSIN, so expected structures are written as SMILES and compared
canonically; rendering tests check the artifact formats rather than
pixel-perfect pictures.
"""

import pytest
from rdkit import Chem

from chemscripts.OrganicStructures import (
    NameParseError,
    StructureDrawing,
    drawStructure,
    nameToFormula,
    nameToSmiles,
    parseNameToMol,
    structureToAscii,
)


def canonical(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None, f"test bug: bad expected SMILES {smiles!r}"
    return Chem.MolToSmiles(mol)


# =============================================================
# Name parsing across the covered families
# =============================================================

@pytest.mark.parametrize(
    "name, expected_smiles",
    [
        # Alkanes
        ("methane", "C"),
        ("propane", "CCC"),
        ("2-methylpropane", "CC(C)C"),
        ("2,2-dimethylbutane", "CC(C)(C)CC"),
        ("pentane", "CCCCC"),
        # Haloalkanes
        ("2-chloropropane", "ClC(C)C"),
        ("1-bromo-3-chlorohexane", "BrCCC(Cl)CCC"),
        ("2,2-difluoropropane", "FC(F)(C)C"),
        ("chloromethane", "CCl"),
        # Alkenes and alkynes
        ("ethene", "C=C"),
        ("propene", "CC=C"),
        ("2-butene", "CC=CC"),
        ("ethyne", "C#C"),
        ("propyne", "CC#C"),
        ("1-butyne", "C#CCC"),
        # Aromatic hydrocarbons
        ("benzene", "C1=CC=CC=C1"),
        ("toluene", "Cc1ccccc1"),
        ("ethylbenzene", "CCc1ccccc1"),
        ("1,2-dimethylbenzene", "Cc1ccccc1C"),
        # Alcohols and ethers
        ("ethanol", "CCO"),
        ("hexane-2,4-diol", "CCC(O)CC(C)O"),
        ("2-methylpropan-2-ol", "CC(C)(C)O"),
        ("methoxymethane", "COC"),
        ("ethoxyethane", "CCOCC"),
        # Aldehydes and ketones
        ("ethanal", "CC=O"),
        ("propanal", "CCC=O"),
        ("propanone", "CC(C)=O"),
        ("pentan-3-one", "CCC(=O)CC"),
        # Carboxylic acids and esters
        ("acetic acid", "CC(O)=O"),
        ("ethanoic acid", "CC(O)=O"),
        ("butanoic acid", "CCCC(O)=O"),
        ("methyl ethanoate", "COC(C)=O"),
        ("ethyl propanoate", "CCOC(=O)CC"),
        # Amines and amides
        ("ethylamine", "CCN"),
        ("propan-1-amine", "CCCN"),
        ("ethanamide", "CC(N)=O"),
        ("N-methylethanamide", "CNC(C)=O"),
    ],
)
def test_name_to_smiles(name, expected_smiles):
    assert nameToSmiles(name) == canonical(expected_smiles)


@pytest.mark.parametrize(
    "name, expected_formula",
    [
        ("propane", "C3H8"),
        ("2-chloropropane", "C3H7Cl"),
        ("1-bromo-3-chlorohexane", "C6H12BrCl"),
        ("ethene", "C2H4"),
        ("ethyne", "C2H2"),
        ("benzene", "C6H6"),
        ("ethanol", "C2H6O"),
        ("propanone", "C3H6O"),
        ("acetic acid", "C2H4O2"),
        ("ethylamine", "C2H7N"),
        ("ethanamide", "C2H5NO"),
    ],
)
def test_name_to_formula(name, expected_formula):
    assert nameToFormula(name) == expected_formula


def test_parse_name_to_mol_has_2d_conformer():
    mol = parseNameToMol("2-methylpropane")
    assert mol.GetNumAtoms() == 4
    conf = mol.GetConformer()
    # 2D depiction coordinates must be present and non-degenerate
    points = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
    assert any(p.x != points[0].x or p.y != points[0].y for p in points)


# =============================================================
# Error handling (fail hard, fail descriptively)
# =============================================================

def test_unparsable_name_raises():
    with pytest.raises(NameParseError, match="frobnicate"):
        nameToSmiles("frobnicate")


def test_empty_name_raises():
    with pytest.raises(NameParseError, match="empty"):
        nameToSmiles("   ")


def test_non_string_name_raises_type_error():
    with pytest.raises(TypeError, match="string"):
        drawStructure(42)
    with pytest.raises(TypeError, match="string"):
        parseNameToMol(["propane"])


def test_error_message_includes_the_offending_name():
    with pytest.raises(NameParseError) as excinfo:
        nameToSmiles("2-wronglpropane")
    assert "2-wronglpropane" in str(excinfo.value)


# =============================================================
# Renderings
# =============================================================

def test_draw_structure_returns_drawing_with_metadata():
    drawing = drawStructure("1-bromo-3-chlorohexane")
    assert isinstance(drawing, StructureDrawing)
    assert drawing.name == "1-bromo-3-chlorohexane"
    assert drawing.formula == "C6H12BrCl"
    assert drawing.smiles == canonical("BrCCC(Cl)CCC")


def test_notebook_png_repr_is_valid_png():
    data = drawStructure("benzene")._repr_png_()
    assert data is not None
    assert data.startswith(b"\x89PNG\r\n\x1a\n")


def test_png_and_svg_rendering():
    drawing = drawStructure("2-chloropropane")
    png = drawing.png()
    assert png.startswith(b"\x89PNG")
    svg = drawing.svg()
    assert svg.lstrip().startswith("<?xml")
    assert "<svg" in svg


def test_save_png_and_svg(tmp_path):
    drawing = drawStructure("ethanol")
    png_path = drawing.save(tmp_path / "ethanol.png")
    svg_path = drawing.save(tmp_path / "ethanol.svg")
    assert (tmp_path / "ethanol.png").read_bytes()[:4] == b"\x89PNG"
    svg_text = (tmp_path / "ethanol.svg").read_text(encoding="utf-8")
    assert "<svg" in svg_text
    assert str(png_path) == str(tmp_path / "ethanol.png")


def test_ascii_drawing_is_bounded_and_has_bonds():
    art = structureToAscii("1-bromo-3-chlorohexane")
    lines = art.splitlines()
    assert len(lines) > 1
    assert all(len(line) <= 120 for line in lines)
    joined = "\n".join(lines)
    # carbon labels and heteroatom labels are stamped into the grid
    assert "C" in joined
    assert "Br" in joined and "Cl" in joined
    # some bond character must be present
    assert any(ch in joined for ch in "-/\\|")


@pytest.mark.parametrize(
    "name",
    ["propane", "ethene", "benzene", "ethanol", "acetic acid", "ethylamine"],
)
def test_ascii_drawing_never_crashes(name):
    art = structureToAscii(name)
    assert isinstance(art, str)
    assert art.strip()
