"""
Tests for CoordinationComplex.py (crystal-field theory, Chapter 19 of
OpenStax Chemistry 2e).

Expected spin states, occupations and unpaired-electron counts are the
standard textbook results for well-known complexes; the spin-only magnetic
moments are computed independently as sqrt(n(n+2)) BM.

Run with pytest (`python -m pytest`).
"""

import pytest

from chemscripts.CoordinationComplex import (
    STRONG_FIELD_THRESHOLD,
    SpinAnalysis,
    analyzeComplex,
    createCustomLigand,
    createCustomMetal,
    dElectronCount,
    getLigand,
    getMetal,
    oxidationStateFromCharge,
    spectrochemicalSeries,
)


# =============================================================
# d-electron counts
# =============================================================

@pytest.mark.parametrize(
    "metalSymbol, oxidationState, expectedDCount",
    [
        ("Ti", 3, 1),    # Ti(III), d1
        ("V", 2, 3),     # V(II), d3
        ("Cr", 3, 3),    # Cr(III), d3
        ("Mn", 2, 5),    # Mn(II), d5
        ("Fe", 2, 6),    # Fe(II), d6
        ("Fe", 3, 5),    # Fe(III), d5
        ("Co", 3, 6),    # Co(III), d6
        ("Ni", 2, 8),    # Ni(II), d8
        ("Cu", 2, 9),    # Cu(II), d9
        ("Zn", 2, 10),   # Zn(II), d10
        ("Sc", 3, 0),    # Sc(III), d0
        ("Pd", 2, 8),    # Pd(II), d8
        ("Pt", 2, 8),    # Pt(II), d8
    ],
)
def test_dElectronCount_knownIons(metalSymbol, oxidationState, expectedDCount):
    assert dElectronCount(metalSymbol, oxidationState) == expectedDCount


def test_dElectronCount_caseInsensitive():
    assert dElectronCount("fe", 3) == 5
    assert dElectronCount("ZN", 2) == 10


def test_dElectronCount_rejectsOutOfRange():
    # Fe(IX) would be d-1: impossible for a simple d-block ion.
    with pytest.raises(ValueError, match="d-electron count"):
        dElectronCount("Fe", 9)

    # Zn(0) would be d12: also impossible.
    with pytest.raises(ValueError, match="d-electron count"):
        dElectronCount("Zn", 0)


def test_dElectronCount_rejectsNonInteger():
    with pytest.raises(ValueError, match="integer"):
        dElectronCount("Fe", 2.5)
    with pytest.raises(ValueError, match="integer"):
        dElectronCount("Fe", "2")


# =============================================================
# Oxidation state from complex charge
# =============================================================

def test_oxidationStateFromCharge_hexacyanoferrate():
    # [Fe(CN)6]^4-: 6 x -1 = -6, so Fe is +2.
    assert oxidationStateFromCharge("Fe", [("CN-", 6)], -4) == 2


def test_oxidationStateFromCharge_trisEnCobalt():
    # [Co(en)3]^3+: en is neutral, so Co is +3.
    assert oxidationStateFromCharge("Co", [("en", 3)], 3) == 3


def test_oxidationStateFromCharge_rejectsNonIntegerCharge():
    with pytest.raises(ValueError, match="integer"):
        oxidationStateFromCharge("Fe", [("CN-", 6)], -4.5)


# =============================================================
# Classic octahedral spin-state cases
# =============================================================

def test_hexacyanoferrateII_lowSpinD6():
    # [Fe(CN)6]^4-: strong field, low-spin d6, all paired (diamagnetic).
    analysis = analyzeComplex("Fe", [("CN-", 6)], charge=-4)

    assert isinstance(analysis, SpinAnalysis)
    assert analysis.dElectronCount == 6
    assert analysis.oxidationState == 2
    assert analysis.geometry == "octahedral"
    assert analysis.coordinationNumber == 6
    assert analysis.isStrongField is True
    assert analysis.spinState == "low-spin"
    assert analysis.occupation == [2, 2, 2, 0, 0]
    assert analysis.lowerElectrons == 6
    assert analysis.upperElectrons == 0
    assert analysis.unpairedElectrons == 0
    assert analysis.magneticMomentBM == pytest.approx(0.0)
    assert analysis.complexFormula == "[Fe(CN-)6]^4-"


def test_hexaaquaironII_highSpinD6():
    # [Fe(H2O)6]^2+: weak field, high-spin d6 -> t2g^4 eg^2, 4 unpaired.
    analysis = analyzeComplex("Fe", [("H2O", 6)], charge=2)

    assert analysis.spinState == "high-spin"
    assert analysis.occupation == [2, 1, 1, 1, 1]
    assert analysis.unpairedElectrons == 4
    # Independently computed spin-only moment: sqrt(4 * 6) = 4.90 BM.
    assert analysis.magneticMomentBM == pytest.approx((4 * 6) ** 0.5)


def test_hexafluoroferrateIII_highSpinD5():
    # [FeF6]^3-: weak field, high-spin d5 -> 5 unpaired, maximum moment.
    analysis = analyzeComplex("Fe", [("F-", 6)], charge=-3)

    assert analysis.dElectronCount == 5
    assert analysis.spinState == "high-spin"
    assert analysis.occupation == [1, 1, 1, 1, 1]
    assert analysis.unpairedElectrons == 5
    assert analysis.magneticMomentBM == pytest.approx(35 ** 0.5)  # 5.92 BM


def test_hexaamminecobaltIII_lowSpinD6():
    # [Co(NH3)6]^3+: NH3 is at/above the strong-field threshold.
    analysis = analyzeComplex("Co", [("NH3", 6)], charge=3)

    assert analysis.dElectronCount == 6
    assert analysis.isStrongField is True
    assert analysis.spinState == "low-spin"
    assert analysis.unpairedElectrons == 0


def test_hexafluorocobaltIII_highSpinD6():
    # [CoF6]^3-: the textbook high-spin d6 counterexample.
    analysis = analyzeComplex("Co", [("F-", 6)], charge=-3)

    assert analysis.spinState == "high-spin"
    assert analysis.occupation == [2, 1, 1, 1, 1]
    assert analysis.unpairedElectrons == 4


def test_trisEthylenediaminecobaltIII_bidentateLowSpin():
    # [Co(en)3]^3+: en is bidentate (CN = 6 from 3 ligands), low-spin d6.
    analysis = analyzeComplex("Co", [("en", 3)], charge=3)

    assert analysis.coordinationNumber == 6
    assert analysis.geometry == "octahedral"
    assert analysis.oxidationState == 3
    assert analysis.spinState == "low-spin"
    assert analysis.unpairedElectrons == 0
    assert analysis.complexFormula == "[Co(en)3]^3+"


def test_mixedLigand_oxalateAndWater():
    # [Fe(C2O4)3]^3- (three bidentate oxalates): Fe(III), d5.
    # Oxalate (rank 6.0) is below the strong-field threshold -> high spin.
    analysis = analyzeComplex("Fe", [("C2O4^2-", 3)], charge=-3)

    assert analysis.coordinationNumber == 6
    assert analysis.dElectronCount == 5
    assert analysis.isStrongField is False
    assert analysis.spinState == "high-spin"
    assert analysis.unpairedElectrons == 5


# =============================================================
# Cases with no high/low-spin choice
# =============================================================

@pytest.mark.parametrize(
    "metalSymbol, charge, expectedUnpaired, expectedOccupation",
    [
        # d0: [Sc(H2O)6]^3+
        ("Sc", 3, 0, [0, 0, 0, 0, 0]),
        # d3: [Cr(H2O)6]^3+ -> t2g^3, 3 unpaired
        ("Cr", 3, 3, [1, 1, 1, 0, 0]),
        # d8: [Ni(H2O)6]^2+ -> t2g^6 eg^2, 2 unpaired (same either way)
        ("Ni", 2, 2, [2, 2, 2, 1, 1]),
        # d9: [Cu(H2O)6]^2+ -> t2g^6 eg^3, 1 unpaired
        ("Cu", 2, 1, [2, 2, 2, 2, 1]),
        # d10: [Zn(NH3)4]^2+ (tetrahedral) -> all paired
        ("Zn", 2, 0, [2, 2, 2, 2, 2]),
    ],
)
def test_noSpinChoiceCases(
    metalSymbol, charge, expectedUnpaired, expectedOccupation
):
    ligands = [("H2O", 6)] if metalSymbol != "Zn" else [("NH3", 4)]
    analysis = analyzeComplex(metalSymbol, ligands, charge=charge)

    assert analysis.occupation == expectedOccupation
    assert analysis.unpairedElectrons == expectedUnpaired

    if metalSymbol == "Zn":
        assert analysis.geometry == "tetrahedral"
        assert analysis.spinState == "high-spin (forced)"
    else:
        assert "not applicable" in analysis.spinState


def test_d3_titaniumIII_moment():
    # [Ti(H2O)6]^3+: d1, one unpaired electron, mu = sqrt(3) = 1.73 BM.
    analysis = analyzeComplex("Ti", [("H2O", 6)], charge=3)

    assert analysis.dElectronCount == 1
    assert analysis.unpairedElectrons == 1
    assert analysis.magneticMomentBM == pytest.approx(3 ** 0.5, rel=1e-3)


# =============================================================
# Tetrahedral and square planar
# =============================================================

def test_tetrachloronickelateII_tetrahedralHighSpin():
    # [NiCl4]^2-: tetrahedral d8 -> always high-spin, 2 unpaired.
    analysis = analyzeComplex("Ni", [("Cl-", 4)], charge=-2)

    assert analysis.geometry == "tetrahedral"
    assert analysis.spinState == "high-spin (forced)"
    # e^4 t2^4 -> 2 unpaired electrons.
    assert analysis.lowerElectrons == 4
    assert analysis.upperElectrons == 4
    assert analysis.unpairedElectrons == 2
    assert analysis.magneticMomentBM == pytest.approx((2 * 4) ** 0.5)


def test_tetracyanonickelateII_squarePlanarDiamagnetic():
    # [Ni(CN)4]^2-: square planar d8 -> all paired, diamagnetic.
    analysis = analyzeComplex(
        "Ni", [("CN-", 4)], charge=-2, geometry="squarePlanar"
    )

    assert analysis.spinState == "low-spin (forced)"
    assert analysis.unpairedElectrons == 0
    assert analysis.magneticMomentBM == pytest.approx(0.0)
    # dx2-y2 (highest orbital) must be empty for d8.
    assert analysis.occupation == [2, 2, 2, 2, 0]
    assert analysis.occupationSummary().endswith("dx2-y2^0")


def test_squarePlanarD9_oneUnpaired():
    analysis = analyzeComplex(
        "Cu", [("NH3", 4)], charge=2, geometry="squarePlanar"
    )

    assert analysis.dElectronCount == 9
    assert analysis.unpairedElectrons == 1
    assert analysis.magneticMomentBM == pytest.approx(3 ** 0.5, rel=1e-3)


def test_tetrahedralStrongLigandStillHighSpin():
    # Even with CN- (very strong field), a tetrahedral complex stays
    # high-spin because dt is always smaller than the pairing energy.
    analysis = analyzeComplex("Ni", [("CN-", 4)], charge=-2)

    assert analysis.geometry == "tetrahedral"
    assert analysis.spinState == "high-spin (forced)"
    assert analysis.unpairedElectrons == 2


# =============================================================
# Convenience inputs and lookups
# =============================================================

def test_ligandAliasesResolve():
    assert getLigand("ox").name == "C2O4^2-"
    assert getLigand("ETHYLENEDIAMINE").name == "en"
    assert getLigand("cyano").name == "CN-"
    assert getLigand("aqua").name == "H2O"


def test_mixedSpecListWithCounts():
    # [Co(NH3)4Cl2]+: 4 neutral ammines + 2 chlorides, Co(III), d6.
    analysis = analyzeComplex(
        "Co", ["NH3", ("Cl-", 2), "NH3", "NH3", "NH3"], charge=1
    )

    assert analysis.coordinationNumber == 6
    assert analysis.oxidationState == 3
    # The strongest ligand present (NH3) decides the field strength,
    # so this mixed complex is treated as strong field -> low-spin d6
    # (consistent with Co(III), which is essentially always low-spin).
    assert analysis.spinState == "low-spin"
    assert analysis.complexFormula == "[Co(NH3)4(Cl-)2]^+"


def test_ligandInstanceAcceptedDirectly():
    en = getLigand("en")
    analysis = analyzeComplex("Co", [en, en, en], charge=3)

    assert analysis.coordinationNumber == 6
    assert analysis.spinState == "low-spin"


def test_spectrochemicalSeriesOrder():
    series = spectrochemicalSeries()

    # Monotonically increasing field strength.
    ranks = [getLigand(name).fieldStrength for name in series]
    assert ranks == sorted(ranks)

    # All required ligands are present, in the expected relative order.
    for required in ["I-", "Br-", "Cl-", "F-", "H2O", "C2O4^2-", "NH3",
                     "en", "NO2-", "CN-"]:
        assert required in series

    assert series.index("I-") < series.index("Br-")
    assert series.index("Br-") < series.index("Cl-")
    assert series.index("Cl-") < series.index("F-")
    assert series.index("F-") < series.index("H2O")
    assert series.index("H2O") < series.index("C2O4^2-")
    assert series.index("C2O4^2-") < series.index("NH3")
    assert series.index("NH3") < series.index("en")
    assert series.index("en") < series.index("NO2-")
    assert series.index("NO2-") < series.index("CN-")


def test_strongFieldThresholdIsNH3():
    assert STRONG_FIELD_THRESHOLD == getLigand("NH3").fieldStrength


# =============================================================
# Custom species
# =============================================================

def test_createCustomLigand_andUseIt():
    ligand = createCustomLigand(
        "testLigandX", fieldStrength=9.0, denticity=1, charge=-1
    )

    assert ligand.isCustom is True

    # Resolvable by name in a complex: strong field -> low-spin d5
    # (Fe(III) with 6 anionic ligands), t2g^5 with one unpaired electron.
    analysis = analyzeComplex("Fe", [("testLigandX", 6)], charge=-3)

    assert analysis.isStrongField is True
    assert analysis.dElectronCount == 5
    assert analysis.spinState == "low-spin"
    assert analysis.unpairedElectrons == 1


def test_createCustomMetal_andUseIt():
    metal = createCustomMetal("Xx", group=8, name="testium", period=4)

    assert metal.isCustom is True

    # Group 8, +2 -> d6; with weak-field water -> high spin, 4 unpaired.
    analysis = analyzeComplex("Xx", [("H2O", 6)], charge=2)

    assert analysis.dElectronCount == 6
    assert analysis.spinState == "high-spin"
    assert analysis.unpairedElectrons == 4


def test_createCustomLigand_rejectsDuplicates():
    createCustomLigand("testLigandY", 5.0, 1, 0)
    with pytest.raises(ValueError, match="already exists"):
        createCustomLigand("testLigandY", 5.0, 1, 0)


def test_createCustomMetal_rejectsDuplicates():
    createCustomMetal("Yy", group=6)
    with pytest.raises(ValueError, match="already exists"):
        createCustomMetal("Yy", group=6)


def test_createCustomLigand_rejectsInvalidDenticity():
    with pytest.raises(ValueError, match="denticity"):
        createCustomLigand("testLigandZ", 5.0, 0, 0)


# =============================================================
# Failure modes (fail hard with descriptive errors)
# =============================================================

def test_unknownLigand_raises():
    with pytest.raises(ValueError, match="Unknown ligand"):
        analyzeComplex("Fe", [("NOPE", 6)], charge=2)


def test_unknownMetal_raises():
    with pytest.raises(ValueError, match="Unknown metal"):
        analyzeComplex("Zz", [("H2O", 6)], charge=2)


def test_missingChargeAndOxidationState_raises():
    with pytest.raises(ValueError, match="charge or the metal"):
        analyzeComplex("Fe", [("CN-", 6)])


def test_inconsistentChargeAndOxidationState_raises():
    with pytest.raises(ValueError, match="Inconsistent"):
        analyzeComplex(
            "Fe", [("CN-", 6)], charge=-4, oxidationState=3
        )


def test_coordinationNumberMismatch_raises():
    # Six ligands cannot be tetrahedral.
    with pytest.raises(ValueError, match="coordination number"):
        analyzeComplex("Fe", [("H2O", 6)], charge=2, geometry="tetrahedral")


def test_unsupportedCoordinationNumber_raises():
    # Five monodentate ligands: no geometry can be inferred.
    with pytest.raises(ValueError, match="Cannot infer"):
        analyzeComplex("Fe", [("H2O", 5)], charge=2)


def test_unknownGeometry_raises():
    with pytest.raises(ValueError, match="Unknown geometry"):
        analyzeComplex(
            "Fe", [("H2O", 6)], charge=2, geometry="trigonalPrismatic"
        )


def test_zeroLigands_raises():
    with pytest.raises(ValueError):
        analyzeComplex("Fe", [], charge=2)


# =============================================================
# ASCII diagram
# =============================================================

def test_diagram_octahedralStructure():
    analysis = analyzeComplex("Fe", [("CN-", 6)], charge=-4)
    diagram = analysis.diagram

    # First line is a self-describing title: formula + spin state.
    titleLine = diagram.splitlines()[0]
    assert "[Fe(CN-)6]^4-" in titleLine
    assert "low-spin" in titleLine
    assert "octahedral" in titleLine
    assert "d6" in titleLine

    # Level labels, gap label and orbital labels are present.
    assert "eg" in diagram
    assert "t2g" in diagram
    assert "Δo" in diagram
    assert "dz2" in diagram and "dx2-y2" in diagram
    assert "dxy" in diagram and "dxz" in diagram and "dyz" in diagram

    # Low-spin d6: exactly three paired orbitals in the t2g row, none in eg.
    t2gRow = next(line for line in diagram.splitlines() if "↑↓" in line)
    assert t2gRow.count("↑↓") == 3
    assert diagram.count("↑") == 3  # one up-arrow per paired orbital
    assert diagram.count("↓") == 3

    # Box-drawing characters present.
    assert "┌" in diagram and "┐" in diagram and "│" in diagram


def test_diagram_highSpinD6ShowsEgElectrons():
    analysis = analyzeComplex("Fe", [("H2O", 6)], charge=2)
    diagram = analysis.diagram

    # t2g^4 eg^2: five up-arrows (one paired + four single), one down-arrow.
    assert diagram.count("↑") == 5
    assert diagram.count("↓") == 1


def test_diagram_tetrahedralUsesT2AndE():
    analysis = analyzeComplex("Ni", [("Cl-", 4)], charge=-2)
    diagram = analysis.diagram

    assert "e " in diagram or "e" in diagram
    assert "t2" in diagram
    assert "Δt" in diagram


def test_diagram_squarePlanarIsLadder():
    analysis = analyzeComplex(
        "Ni", [("CN-", 4)], charge=-2, geometry="squarePlanar"
    )
    diagram = analysis.diagram

    # Five labeled single-orbital levels.
    for label in ["dxz", "dyz", "dz2", "dxy", "dx2-y2"]:
        assert label in diagram
    # Four filled orbitals for d8.
    assert diagram.count("↑↓") == 4


def test_strMethodContainsReport():
    analysis = analyzeComplex("Fe", [("CN-", 6)], charge=-4)
    report = str(analysis)

    assert "[Fe(CN-)6]^4-" in report
    assert "low-spin" in report
    assert "0.00 BM" in report
    assert analysis.diagram in report
