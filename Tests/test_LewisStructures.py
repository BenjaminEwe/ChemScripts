"""Tests for chemscripts.LewisStructures."""

import pytest

from chemscripts import (
    LewisAtom,
    LewisStructure,
    LewisStructureError,
    drawLewisStructure,
    printLewisStructure,
)
from chemscripts.ChemFormula import FormulaParseError


# =============================================================
# Helpers
# =============================================================

def atomOf(structure: LewisStructure, index: int) -> LewisAtom:
    return structure.atoms[index]


def fcMap(structure: LewisStructure) -> dict[str, list[int]]:
    """Formal charges grouped by element symbol, sorted per element."""
    result: dict[str, list[int]] = {}
    for atom in structure.atoms:
        result.setdefault(atom.symbol, []).append(atom.formalCharge)
    return {symbol: sorted(values) for symbol, values in result.items()}


def lpMap(structure: LewisStructure) -> dict[str, list[int]]:
    result: dict[str, list[int]] = {}
    for atom in structure.atoms:
        result.setdefault(atom.symbol, []).append(atom.lonePairs)
    return result


def centralBondOrders(structure: LewisStructure) -> list[int]:
    """Bond orders of the central atom's bonds, in atom order."""
    return [
        structure.atoms[i].bondOrder
        for i, atom in enumerate(structure.atoms)
        if atom.parent == 0
    ]


# =============================================================
# The motivating example
# =============================================================

class TestIcl2Minus:
    def test_builds(self):
        structure = drawLewisStructure("ICl2^-")
        assert structure.formula == "ICl2^-"
        assert structure.charge == -1
        assert structure.totalValenceElectrons == 22

    def test_electron_assignment(self):
        structure = drawLewisStructure("ICl2^-")
        assert structure.centralAtom == "I"
        assert centralBondOrders(structure) == [1, 1]
        assert lpMap(structure) == {"I": [3], "Cl": [3, 3]}
        assert fcMap(structure) == {"I": [-1], "Cl": [0, 0]}

    def test_vsepr(self):
        structure = drawLewisStructure("ICl2^-")
        assert structure.vseprClass == "AX2E3"
        assert structure.molecularGeometry == "linear"

    def test_drawing_shows_bonds_and_lone_pairs(self):
        drawing = drawLewisStructure("ICl2^-").toAscii()
        assert "Cl-I" in drawing.replace("⁻", "")
        assert drawing.count("..") >= 8  # 9 lone pairs drawn as '..'
        assert "Valence electrons: 22" in drawing
        assert "AX2E3" in drawing

    def test_print_runs(self, capsys):
        printLewisStructure("ICl2^-")
        output = capsys.readouterr().out
        assert "Cl" in output and "I" in output

    def test_print_radical_prints_note_instead_of_raising(self, capsys):
        printLewisStructure("NO")  # must not raise
        output = capsys.readouterr().out
        assert "odd (unpaired) electrons" in output
        assert "not supported" in output

    def test_print_other_unsupported_prints_reason(self, capsys):
        printLewisStructure("MnO4^-")  # must not raise
        output = capsys.readouterr().out
        assert "Cannot draw a Lewis structure for 'MnO4^-'" in output
        assert "main-group" in output

    def test_print_malformed_formula_still_raises(self):
        with pytest.raises(FormulaParseError):
            printLewisStructure("ICl2^^-")

    def test_draw_still_raises_for_radicals(self):
        with pytest.raises(LewisStructureError, match="odd"):
            drawLewisStructure("NO")


# =============================================================
# Simple molecules
# =============================================================

class TestSimpleMolecules:
    def test_water(self):
        structure = drawLewisStructure("H2O")
        assert structure.totalValenceElectrons == 8
        assert structure.centralAtom == "O"
        assert lpMap(structure) == {"O": [2], "H": [0, 0]}
        assert all(fc == 0 for atom in structure.atoms for fc in [atom.formalCharge])
        assert structure.vseprClass == "AX2E2"
        assert structure.molecularGeometry == "bent"

    def test_ammonia(self):
        structure = drawLewisStructure("NH3")
        assert structure.vseprClass == "AX3E1"
        assert structure.molecularGeometry == "trigonal pyramidal"
        assert lpMap(structure) == {"N": [1], "H": [0, 0, 0]}

    def test_methane(self):
        structure = drawLewisStructure("CH4")
        assert structure.vseprClass == "AX4"
        assert structure.molecularGeometry == "tetrahedral"

    def test_carbon_dioxide(self):
        structure = drawLewisStructure("CO2")
        assert centralBondOrders(structure) == [2, 2]
        assert lpMap(structure) == {"C": [0], "O": [2, 2]}
        assert structure.molecularGeometry == "linear"

    def test_dinitrogen_triple_bond(self):
        structure = drawLewisStructure("N2")
        assert structure.totalValenceElectrons == 10
        assert structure.atoms[1].bondOrder == 3
        assert lpMap(structure) == {"N": [1, 1]}

    def test_dioxygen_double_bond(self):
        structure = drawLewisStructure("O2")
        assert structure.atoms[1].bondOrder == 2
        assert lpMap(structure) == {"O": [2, 2]}

    def test_carbon_monoxide(self):
        structure = drawLewisStructure("CO")
        assert structure.atoms[1].bondOrder == 3
        assert fcMap(structure) == {"C": [-1], "O": [+1]}

    def test_hydrogen_chloride(self):
        structure = drawLewisStructure("HCl")
        assert structure.atoms[1].bondOrder == 1
        assert lpMap(structure) == {"H": [0], "Cl": [3]}

    def test_hydrogen_cyanide_like_ion(self):
        # CN^-: C≡N with the lone pair and negative charge on carbon.
        structure = drawLewisStructure("CN^-")
        assert structure.atoms[1].bondOrder == 3
        assert fcMap(structure) == {"C": [-1], "N": [0]}

    def test_hydroxide(self):
        structure = drawLewisStructure("OH^-")
        assert structure.totalValenceElectrons == 8
        assert fcMap(structure) == {"H": [0], "O": [-1]}

    def test_dihydrogen(self):
        structure = drawLewisStructure("H2")
        assert structure.atoms[1].bondOrder == 1
        assert structure.atoms[0].lonePairs == 0


# =============================================================
# Polyatomic ions and hypervalent species
# =============================================================

class TestIonsAndHypervalent:
    def test_ammonium(self):
        structure = drawLewisStructure("NH4^+")
        assert structure.totalValenceElectrons == 8
        assert fcMap(structure) == {"N": [+1], "H": [0, 0, 0, 0]}

    def test_sulfate_minimizes_formal_charges(self):
        structure = drawLewisStructure("SO4^2-")
        assert structure.totalValenceElectrons == 32
        assert sorted(centralBondOrders(structure)) == [1, 1, 2, 2]
        assert fcMap(structure) == {"S": [0], "O": [-1, -1, 0, 0]}
        assert any("Resonance" in note for note in structure.notes)

    def test_nitrate(self):
        structure = drawLewisStructure("NO3^-")
        assert sorted(centralBondOrders(structure)) == [1, 1, 2]
        assert fcMap(structure) == {"N": [+1], "O": [-1, -1, 0]}
        assert any("Resonance" in note for note in structure.notes)

    def test_carbonate(self):
        structure = drawLewisStructure("CO3^2-")
        assert sorted(centralBondOrders(structure)) == [1, 1, 2]
        assert fcMap(structure) == {"C": [0], "O": [-1, -1, 0]}

    def test_carbonate_nitrate_keep_period2_octet(self):
        # The period-2 central atoms must not be hypervalent.
        for species in ("NO3^-", "CO3^2-"):
            structure = drawLewisStructure(species)
            assert structure.electronCount(0) == 8

    def test_xenon_tetrafluoride(self):
        structure = drawLewisStructure("XeF4")
        assert structure.totalValenceElectrons == 36
        assert lpMap(structure) == {"Xe": [2], "F": [3, 3, 3, 3]}
        assert structure.vseprClass == "AX4E2"
        assert structure.molecularGeometry == "square planar"

    def test_xenon_difluoride(self):
        structure = drawLewisStructure("XeF2")
        assert structure.vseprClass == "AX2E3"
        assert structure.molecularGeometry == "linear"

    def test_sulfur_hexafluoride(self):
        structure = drawLewisStructure("SF6")
        assert centralBondOrders(structure) == [1] * 6
        assert structure.electronCount(0) == 12
        assert structure.molecularGeometry == "octahedral"

    def test_chlorine_trifluoride(self):
        structure = drawLewisStructure("ClF3")
        assert lpMap(structure) == {"Cl": [2], "F": [3, 3, 3]}
        assert structure.molecularGeometry == "T-shaped"

    def test_sulfur_tetrafluoride(self):
        structure = drawLewisStructure("SF4")
        assert structure.vseprClass == "AX4E1"
        assert structure.molecularGeometry == "seesaw"

    def test_phosphorus_pentachloride(self):
        structure = drawLewisStructure("PCl5")
        assert structure.electronCount(0) == 10
        assert structure.molecularGeometry == "trigonal bipyramidal"

    def test_boron_trifluoride_deficient(self):
        structure = drawLewisStructure("BF3")
        assert structure.electronCount(0) == 6
        assert fcMap(structure) == {"B": [0], "F": [0, 0, 0]}
        assert any("electron-deficient" in note for note in structure.notes)

    def test_perchlorate_three_double_bonds(self):
        structure = drawLewisStructure("ClO4^-")
        assert sorted(centralBondOrders(structure)) == [1, 2, 2, 2]
        assert fcMap(structure) == {"Cl": [0], "O": [-1, 0, 0, 0]}

    def test_hypervalent_note(self):
        structure = drawLewisStructure("SF6")
        assert any("hypervalent" in note for note in structure.notes)


# =============================================================
# Oxyacids (hydrogen on terminal atoms)
# =============================================================

class TestOxyacids:
    def test_sulfuric_acid(self):
        structure = drawLewisStructure("H2SO4")
        assert structure.formula == "H2SO4"
        assert structure.centralAtom == "S"
        assert sorted(centralBondOrders(structure)) == [1, 1, 2, 2]
        assert fcMap(structure) == {"S": [0], "O": [0, 0, 0, 0], "H": [0, 0]}
        # Both H atoms sit on O atoms.
        hParents = [
            atom.parent for atom in structure.atoms if atom.symbol == "H"
        ]
        assert all(structure.atoms[p].symbol == "O" for p in hParents)

    def test_nitric_acid(self):
        structure = drawLewisStructure("HNO3")
        assert structure.centralAtom == "N"
        assert sorted(centralBondOrders(structure)) == [1, 1, 2]
        assert fcMap(structure) == {"N": [+1], "O": [-1, 0, 0], "H": [0]}
        assert any("Resonance" in note for note in structure.notes)

    def test_phosphoric_acid(self):
        structure = drawLewisStructure("H3PO4")
        assert sorted(centralBondOrders(structure)) == [1, 1, 1, 2]
        # Every O is neutral: the double-bonded one and the three O-H ones.
        assert fcMap(structure) == {"P": [0], "O": [0, 0, 0, 0], "H": [0, 0, 0]}

    def test_carbonic_acid(self):
        structure = drawLewisStructure("H2CO3")
        assert structure.centralAtom == "C"
        assert sorted(centralBondOrders(structure)) == [1, 1, 2]
        assert fcMap(structure) == {"C": [0], "O": [0, 0, 0], "H": [0, 0]}
        assert structure.electronCount(0) == 8  # period-2 octet kept

    def test_hypochlorous_acid(self):
        structure = drawLewisStructure("HClO")
        assert structure.centralAtom == "Cl"
        # H bonded to the O, not to the Cl.
        hParent = next(
            atom.parent for atom in structure.atoms if atom.symbol == "H"
        )
        assert structure.atoms[hParent].symbol == "O"
        assert fcMap(structure) == {"Cl": [0], "O": [0], "H": [0]}

    def test_formaldehyde_h_on_central(self):
        # With only one O, the H atoms belong on the central carbon.
        structure = drawLewisStructure("CH2O")
        assert structure.centralAtom == "C"
        hParents = [
            atom.parent for atom in structure.atoms if atom.symbol == "H"
        ]
        assert all(p == 0 for p in hParents)
        assert sorted(centralBondOrders(structure)) == [1, 1, 2]
        assert fcMap(structure) == {"C": [0], "O": [0], "H": [0, 0]}

    def test_methanol(self):
        structure = drawLewisStructure("CH3OH")
        assert fcMap(structure) == {"C": [0], "O": [0], "H": [0, 0, 0, 0]}
        # One H on O, three on C.
        hOnO = [
            atom for atom in structure.atoms
            if atom.symbol == "H" and structure.atoms[atom.parent].symbol == "O"
        ]
        assert len(hOnO) == 1

    def test_chloromethane(self):
        structure = drawLewisStructure("CH3Cl")
        hParents = [
            atom.parent for atom in structure.atoms if atom.symbol == "H"
        ]
        assert all(p == 0 for p in hParents)  # all H on the central C
        assert fcMap(structure) == {"C": [0], "Cl": [0], "H": [0, 0, 0]}

    def test_lithium_hydroxide(self):
        structure = drawLewisStructure("LiOH")
        assert fcMap(structure) == {"Li": [0], "O": [0], "H": [0]}


# =============================================================
# Monatomic ions
# =============================================================

class TestMonatomicIons:
    def test_chloride(self):
        structure = drawLewisStructure("Cl^-")
        assert structure.atoms[0].lonePairs == 4
        assert structure.atoms[0].formalCharge == -1
        assert "Cl" in structure.toAscii()

    def test_sodium(self):
        structure = drawLewisStructure("Na^+")
        assert structure.atoms[0].lonePairs == 0
        assert structure.atoms[0].formalCharge == +1

    def test_hydride(self):
        structure = drawLewisStructure("H^-")
        assert structure.atoms[0].lonePairs == 1

    def test_proton(self):
        # A proton is just H+ with no electrons to place.
        structure = drawLewisStructure("H^+")
        assert structure.atoms[0].lonePairs == 0
        assert structure.atoms[0].formalCharge == +1

    def test_overcharged_rejected(self):
        # Cl^3- would own 10 electrons, more than any main-group atom holds.
        with pytest.raises(LewisStructureError, match="exceeding"):
            drawLewisStructure("Cl^3-")


# =============================================================
# Rendering details
# =============================================================

class TestRendering:
    def test_bond_order_glyphs(self):
        assert "=" in drawLewisStructure("CO2").toAscii()
        assert "≡" in drawLewisStructure("N2").toAscii()
        assert "|" in drawLewisStructure("CH4").toAscii()

    def test_formal_charge_superscripts(self):
        drawing = drawLewisStructure("NO3^-").toAscii()
        assert "N⁺" in drawing
        assert "O⁻" in drawing

    def test_summary_lines(self):
        text = drawLewisStructure("H2O").toAscii()
        assert "Valence electrons: 8 = 6 (O) + 2×1 (H)" in text
        assert "Bonds: H–O ×2 (single)" in text
        assert "Lone pairs: O: 2, H: 0" in text
        assert "Formal charges: O: 0, H: 0 (×2) (all zero)" in text

    def test_charge_breakdown_line(self):
        text = drawLewisStructure("ICl2^-").toAscii()
        assert "− 1 (for the −1 charge)" in text

    def test_str_equals_toascii(self):
        structure = drawLewisStructure("H2O")
        assert str(structure) == structure.toAscii()

    def test_no_drawing_glyphs_lost(self):
        # Multi-bond glyphs survive rendering, including the vertical
        # double bond of ClO4^-.
        assert "‖" in drawLewisStructure("ClO4^-").toAscii()
        assert "≡" in drawLewisStructure("N2").toAscii()
        # The central row of every polyatomic drawing carries bonds.
        for species in ("ICl2^-", "H2O", "NH3", "CH4", "CO2", "XeF4",
                        "SO4^2-", "H2SO4"):
            drawing = drawLewisStructure(species).toAscii()
            centralRows = [
                line for line in drawing.splitlines()
                if any(glyph in line for glyph in ("-", "=", "≡"))
            ]
            assert centralRows, f"no bond row drawn for {species}"


# =============================================================
# Derived properties
# =============================================================

class TestDerivedProperties:
    def test_bond_order_sum(self):
        structure = drawLewisStructure("SO4^2-")
        assert structure.bondOrderSum(0) == 6  # 2 single + 2 double
        assert structure.electronCount(0) == 12

    def test_bonds_to(self):
        structure = drawLewisStructure("H2O")
        assert structure.bondsTo(0) == [(1, 1), (2, 1)]
        assert structure.bondsTo(1) == [(0, 1)]

    def test_vsepr_none_for_diatomic_and_single(self):
        assert drawLewisStructure("N2").vseprClass is None
        assert drawLewisStructure("Cl^-").vseprClass is None


# =============================================================
# Overrides
# =============================================================

class TestOverrides:
    def test_valence_override(self):
        structure = drawLewisStructure("SO2", valenceElectrons={"S": 4})
        assert structure.totalValenceElectrons == 16
        assert structure.atoms[0].valence == 4
        assert "4 (S)" in structure.toAscii()

    def test_invalid_override_rejected(self):
        with pytest.raises(LewisStructureError, match="integer 1-8"):
            drawLewisStructure("H2O", valenceElectrons={"O": 0})
        with pytest.raises(LewisStructureError, match="integer 1-8"):
            drawLewisStructure("H2O", valenceElectrons={"O": "six"})


# =============================================================
# Failure cases (fail hard, descriptive)
# =============================================================

class TestFailures:
    def test_odd_electrons(self):
        with pytest.raises(LewisStructureError, match="odd"):
            drawLewisStructure("NO")
        with pytest.raises(LewisStructureError, match="odd"):
            drawLewisStructure("NO2")

    def test_chain_topologies_rejected(self):
        with pytest.raises(LewisStructureError, match="topology"):
            drawLewisStructure("H2O2")
        with pytest.raises(LewisStructureError, match="topology"):
            drawLewisStructure("N2O")
        with pytest.raises(LewisStructureError, match="topology"):
            drawLewisStructure("I3^-")

    def test_hydrogen_never_central(self):
        # HO2 would need an H-O-O chain; a star with H central is invalid.
        with pytest.raises(LewisStructureError):
            drawLewisStructure("HO2")

    def test_transition_metals_rejected(self):
        with pytest.raises(LewisStructureError, match="main-group"):
            drawLewisStructure("MnO4^-")
        with pytest.raises(LewisStructureError, match="main-group"):
            drawLewisStructure("Fe^2+")

    def test_free_electron_rejected(self):
        with pytest.raises(LewisStructureError, match="free electron"):
            drawLewisStructure("e^-")

    def test_octet_violation_rejected(self):
        # Oxygen cannot be hypervalent: OF4 would need 10 electrons on O.
        with pytest.raises(LewisStructureError, match="octet"):
            drawLewisStructure("OF4")

    def test_period2_central_octet_violation_rejected(self):
        # NH5^2+ would place 10 electrons on nitrogen.
        with pytest.raises(LewisStructureError, match="octet"):
            drawLewisStructure("NH5^2+")

    def test_too_many_terminals_for_drawing(self):
        structure = drawLewisStructure("XeF8")
        with pytest.raises(LewisStructureError, match="6-direction"):
            structure.toAscii()

    def test_malformed_formula(self):
        with pytest.raises(FormulaParseError):
            drawLewisStructure("ICl2^^-")

    def test_non_string_input(self):
        with pytest.raises(LewisStructureError, match="must be a string"):
            drawLewisStructure(123)  # type: ignore[arg-type]

    def test_empty_species(self):
        with pytest.raises(FormulaParseError):
            drawLewisStructure("   ")

    def test_insufficient_electrons(self):
        # H3+ has 2 electrons but a 3-atom skeleton needs more; the exact
        # complaint is that no central atom can be determined.
        with pytest.raises(LewisStructureError, match="central atom"):
            drawLewisStructure("H3^+")
