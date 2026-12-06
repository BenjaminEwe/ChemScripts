"""
Tests for Stoichiometry.py (gravimetric analysis, OpenStax Chemistry 2e
Chapter 4).

Collected and run with pytest (`python -m pytest`).  Expected values are
computed independently inside each test from molar masses taken from the
periodic table, plus a worked textbook-style answer called out in comments.
"""

import pytest

from chemscripts.Stoichiometry import gravimetricAnalysis

TOL = 1e-9

# Independent molar masses (g/mol), not taken from AtomicMasses.json.
MM_MG = 24.305
MM_S = 32.06
MM_O = 15.999
MM_BA = 137.327
MM_AL = 26.9815385
MM_CL = 35.45

MM_MGSO4 = MM_MG + MM_S + 4 * MM_O          # 120.361
MM_BASO4 = MM_BA + MM_S + 4 * MM_O          # 233.383
MM_AGCL = 107.8682 + MM_CL                  # 143.3182 (Ag from db is fine)
MM_AL2_SO4_3 = 2 * MM_AL + 3 * (MM_S + 4 * MM_O)


# =============================================================
# The motivating example
# =============================================================

def test_mgso4_baso4_textbook_example():
    # A 0.45 g sample containing some MgSO4 is dissolved in water with
    # excess Ba(NO3)2; 0.6 g of BaSO4 precipitates.  Expected answer
    # approximately 68.7%.
    result = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")

    expectedMolesBaSO4 = 0.6 / MM_BASO4
    expectedMolesMgSO4 = expectedMolesBaSO4
    expectedAnalyteMass = expectedMolesMgSO4 * MM_MGSO4
    expectedPercent = 100.0 * expectedAnalyteMass / 0.45

    assert result["molesPrecipitate"] == pytest.approx(expectedMolesBaSO4, rel=TOL)
    assert result["molesAnalyte"] == pytest.approx(expectedMolesMgSO4, rel=TOL)
    assert result["analyteMassGrams"] == pytest.approx(expectedAnalyteMass, rel=TOL)
    assert result["massPercent"] == pytest.approx(expectedPercent, rel=TOL)
    # The stated reference answer.
    assert result["massPercent"] == pytest.approx(68.7, abs=0.1)


def test_mgso4_baso4_result_fields_consistent():
    result = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")

    assert result["sampleMassGrams"] == pytest.approx(0.45, rel=TOL)
    assert result["precipitateMassGrams"] == pytest.approx(0.6, rel=TOL)
    assert result["molesAnalyte"] == pytest.approx(result["molesPrecipitate"], rel=TOL)
    assert result["analyteMassGrams"] == pytest.approx(
        result["molesAnalyte"] * MM_MGSO4, rel=TOL
    )
    assert result["massPercent"] == pytest.approx(
        100.0 * result["analyteMassGrams"] / 0.45, rel=TOL
    )


def test_report_string_format():
    result = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")
    lines = result["report"].splitlines()

    assert len(lines) == 3
    assert lines[0].startswith("Sample weight: 0.45 g")
    assert "Percent of sample that is MgSO4" in lines[1]
    assert lines[1].endswith("%")
    assert lines[2].startswith("Weight of the sample that is actually MgSO4: 0.309")
    assert " g" in lines[2]


def test_pure_sample_gives_100_percent():
    # If the sample is entirely the analyte, the precipitate mass must
    # correspond to exactly the sample mass of analyte.
    sampleMass = 0.25
    precipitateMass = sampleMass * MM_BASO4 / MM_MGSO4
    result = gravimetricAnalysis(
        sampleMass, precipitateMass, "MgSO4", "BaSO4"
    )
    assert result["massPercent"] == pytest.approx(100.0, rel=TOL)
    assert result["analyteMassGrams"] == pytest.approx(sampleMass, rel=TOL)


def test_silver_chloride_precipitation():
    # NaCl in a sample precipitated as AgCl (1:1).  Hand computation:
    # 0.5 g sample, 0.72 g AgCl.
    sampleMass = 0.5
    precipitateMass = 0.72
    result = gravimetricAnalysis(sampleMass, precipitateMass, "NaCl", "AgCl")

    expectedMass = (precipitateMass / MM_AGCL) * (22.98976928 + MM_CL)
    assert result["analyteMassGrams"] == pytest.approx(expectedMass, rel=TOL)
    assert result["massPercent"] == pytest.approx(100.0 * expectedMass / sampleMass, rel=TOL)


def test_non_unity_stoichiometry_aluminum_sulfate():
    # Al2(SO4)3 + 3 Ba(NO3)2 -> 3 BaSO4 + 2 Al(NO3)3: one mole of
    # Al2(SO4)3 produces three moles of BaSO4, so the ratio is 1/3.
    sampleMass = 1.2
    molesAl2SO43 = 0.0015
    precipitateMass = 3.0 * molesAl2SO43 * MM_BASO4

    result = gravimetricAnalysis(
        sampleMass,
        precipitateMass,
        "Al2(SO4)3",
        "BaSO4",
        molesAnalytePerMolePrecipitate=1.0 / 3.0,
    )

    assert result["molesPrecipitate"] == pytest.approx(3.0 * molesAl2SO43, rel=TOL)
    assert result["molesAnalyte"] == pytest.approx(molesAl2SO43, rel=TOL)
    assert result["analyteMassGrams"] == pytest.approx(
        molesAl2SO43 * MM_AL2_SO4_3, rel=TOL
    )
    assert result["massPercent"] == pytest.approx(
        100.0 * molesAl2SO43 * MM_AL2_SO4_3 / sampleMass, rel=TOL
    )


def test_default_ratio_is_one():
    # Same inputs with the default (1:1) must equal an explicit 1.0.
    explicit = gravimetricAnalysis(
        0.45, 0.6, "MgSO4", "BaSO4", molesAnalytePerMolePrecipitate=1.0
    )
    default = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")
    assert explicit["massPercent"] == pytest.approx(default["massPercent"], rel=TOL)
    assert explicit["analyteMassGrams"] == pytest.approx(
        default["analyteMassGrams"], rel=TOL
    )


def test_atomic_masses_override():
    # Forcing wildly wrong atomic masses must change the answer, proving
    # the override is forwarded to the molar-mass computation.
    normal = gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4")
    overridden = gravimetricAnalysis(
        0.45,
        0.6,
        "MgSO4",
        "BaSO4",
        atomicMasses={"Ba": 200.0},
    )
    assert overridden["analyteMassGrams"] == pytest.approx(
        0.6 / (200.0 + MM_S + 4 * MM_O) * MM_MGSO4, rel=TOL
    )
    assert overridden["analyteMassGrams"] != pytest.approx(
        normal["analyteMassGrams"], rel=1e-6
    )


def test_hydrate_analyte_formula():
    # The analyte may be a hydrate: Epsom salt MgSO4·7H2O quantified via
    # BaSO4.  One mole of hydrate still gives one mole of BaSO4.
    hydrateMM = MM_MGSO4 + 7 * (2 * 1.008 + MM_O)
    sampleMass = 0.6
    precipitateMass = 0.4
    result = gravimetricAnalysis(
        sampleMass, precipitateMass, "MgSO4·7H2O", "BaSO4"
    )
    expectedMass = (precipitateMass / MM_BASO4) * hydrateMM
    assert result["analyteMassGrams"] == pytest.approx(expectedMass, rel=1e-6)


# =============================================================
# Failure cases (fail hard with descriptive errors)
# =============================================================

def test_rejects_non_positive_sample_mass():
    with pytest.raises(ValueError, match="sampleMass"):
        gravimetricAnalysis(0.0, 0.6, "MgSO4", "BaSO4")
    with pytest.raises(ValueError, match="sampleMass"):
        gravimetricAnalysis(-0.45, 0.6, "MgSO4", "BaSO4")


def test_rejects_non_positive_precipitate_mass():
    with pytest.raises(ValueError, match="precipitateMass"):
        gravimetricAnalysis(0.45, 0.0, "MgSO4", "BaSO4")
    with pytest.raises(ValueError, match="precipitateMass"):
        gravimetricAnalysis(0.45, -1.0, "MgSO4", "BaSO4")


def test_rejects_non_numeric_masses():
    with pytest.raises(ValueError, match="sampleMass"):
        gravimetricAnalysis("0.45", 0.6, "MgSO4", "BaSO4")
    with pytest.raises(ValueError, match="precipitateMass"):
        gravimetricAnalysis(0.45, None, "MgSO4", "BaSO4")


def test_rejects_non_positive_ratio():
    with pytest.raises(ValueError, match="molesAnalytePerMolePrecipitate"):
        gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4", 0.0)
    with pytest.raises(ValueError, match="molesAnalytePerMolePrecipitate"):
        gravimetricAnalysis(0.45, 0.6, "MgSO4", "BaSO4", -2.0)


def test_rejects_empty_or_non_string_formulas():
    with pytest.raises(ValueError, match="analyteFormula"):
        gravimetricAnalysis(0.45, 0.6, "", "BaSO4")
    with pytest.raises(ValueError, match="precipitateFormula"):
        gravimetricAnalysis(0.45, 0.6, "MgSO4", "  ")
    with pytest.raises(ValueError, match="analyteFormula"):
        gravimetricAnalysis(0.45, 0.6, 42, "BaSO4")


def test_rejects_unparseable_formula():
    from chemscripts.MolarMass import MolarMassError

    with pytest.raises(MolarMassError):
        gravimetricAnalysis(0.45, 0.6, "Xx2Q", "BaSO4")
    with pytest.raises(MolarMassError):
        gravimetricAnalysis(0.45, 0.6, "MgSO4", "Zz9Zz")


def test_rejects_physically_impossible_result():
    # Precipitate mass implying more analyte than the entire sample must
    # fail hard: here 0.45 g sample but enough BaSO4 for ~0.44 g of pure
    # MgSO4... use an even larger precipitate to force the overflow.
    hugePrecipitate = 5.0
    with pytest.raises(ValueError, match="Inconsistent input"):
        gravimetricAnalysis(0.45, hugePrecipitate, "MgSO4", "BaSO4")


def test_accepts_analyte_mass_equal_to_sample():
    # Exactly 100% analyte must be accepted (the check is a strict
    # inequality on overflow).
    sampleMass = 0.3
    precipitateMass = sampleMass * MM_BASO4 / MM_MGSO4
    result = gravimetricAnalysis(sampleMass, precipitateMass, "MgSO4", "BaSO4")
    assert result["massPercent"] == pytest.approx(100.0, rel=1e-9)
