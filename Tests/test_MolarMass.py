"""
Tests for MolarMass.py (molar mass from formula strings; OpenStax
Chemistry 2e, Chapters 2-3).

Expected molar masses are computed by hand from the standard atomic
weights stored in AtomicMasses.json (IUPAC 2021 values, so e.g.
H2O = 2 x 1.008 + 15.999 = 18.015 g/mol exactly under this database).
Run with ``python -m pytest``.
"""

import json
import os

import pytest

import chemscripts
from chemscripts.ChemFormula import FormulaParseError
from chemscripts.MolarMass import (
    ATOMIC_MASSES,
    MolarMassError,
    ParticleCount,
    molarMass,
    molarMassBreakdown,
    particleCount,
)

DATA_FILE = os.path.join(
    os.path.dirname(os.path.abspath(chemscripts.__file__)),
    "AtomicMasses.json",
)


# =============================================================
# Database sanity
# =============================================================

def test_database_matches_file_on_disk():
    with open(DATA_FILE, encoding="utf-8") as fh:
        onDisk = json.load(fh)
    assert ATOMIC_MASSES == onDisk


def test_database_is_complete():
    assert len(ATOMIC_MASSES) == 118
    assert all(mass > 0 for mass in ATOMIC_MASSES.values())
    # Spot checks against IUPAC 2021 standard atomic weights.
    assert ATOMIC_MASSES["H"] == 1.008
    assert ATOMIC_MASSES["C"] == 12.011
    assert ATOMIC_MASSES["Pu"] == 244


# =============================================================
# molarMass — worked examples
# =============================================================

def test_caffeine():
    # 8C + 10H + 4N + 2O
    expected = 8 * 12.011 + 10 * 1.008 + 4 * 14.007 + 2 * 15.999
    assert molarMass("C8H10N4O2") == pytest.approx(expected)  # 194.194 g/mol


def test_plutonium_nitrate():
    # Pu + 2 x (N + 3O)
    expected = 244 + 2 * (14.007 + 3 * 15.999)
    assert molarMass("Pu(NO3)2") == pytest.approx(expected)  # 368.008 g/mol


def test_water():
    assert molarMass("H2O") == pytest.approx(2 * 1.008 + 15.999)


def test_single_element():
    assert molarMass("Fe") == pytest.approx(55.845)


def test_parentheses_and_nesting():
    assert molarMass("Ca(OH)2") == pytest.approx(40.078 + 2 * 17.007)
    assert molarMass("Fe2(SO4)3") == pytest.approx(2 * 55.845 + 3 * 96.056)
    assert molarMass("Fe(CN)6") == pytest.approx(55.845 + 6 * (12.011 + 14.007))


def test_brackets():
    # Tetraamminecopper(II) sulfate
    expected = 63.546 + 4 * (14.007 + 3 * 1.008) + 32.06 + 4 * 15.999
    assert molarMass("[Cu(NH3)4]SO4") == pytest.approx(expected)


def test_charge_does_not_change_mass():
    assert molarMass("SO4^2-") == pytest.approx(32.06 + 4 * 15.999)
    assert molarMass("Fe^3+") == pytest.approx(55.845)


def test_hydrate_all_separators():
    # 4 O from the sulfate plus 5 water molecules.
    expected = 63.546 + 32.06 + 4 * 15.999 + 5 * (2 * 1.008 + 15.999)
    for formula in ("CuSO4·5H2O", "CuSO4.5H2O", "CuSO4*5H2O"):
        assert molarMass(formula) == pytest.approx(expected)


def test_hydrate_element_merging():
    # The hydration waters add extra H and O on top of the CuSO4 body.
    breakdown = molarMassBreakdown("CuSO4·5H2O")
    counts = {el: count for el, (count, _, _) in breakdown.items()}
    assert counts == {"Cu": 1, "S": 1, "O": 9, "H": 10}


def test_multiplier_directly_before_bracket_group():
    # Leading coefficient on a hydrate part, as in Na2CO3.10H2O written
    # with the coefficient before the water.
    assert molarMass("Na2CO3·10H2O") == pytest.approx(
        2 * 22.98976928 + 12.011 + 3 * 15.999 + 10 * 18.015
    )


def test_whitespace_is_tolerated():
    assert molarMass("  C8H10N4O2 ") == pytest.approx(194.194)


def test_breakdown_values():
    breakdown = molarMassBreakdown("H2O")
    assert breakdown == {
        "H": (2, 2 * 1.008, 100 * 2 * 1.008 / (2 * 1.008 + 15.999)),
        "O": (1, 15.999, 100 * 15.999 / (2 * 1.008 + 15.999)),
    }


def test_breakdown_is_sorted_alphabetically():
    assert list(molarMassBreakdown("C8H10N4O2")) == ["C", "H", "N", "O"]


def test_breakdown_contributions_sum_to_molar_mass():
    formula = "Ca3(PO4)2"
    total = sum(contribution for _, contribution, _ in
                molarMassBreakdown(formula).values())
    assert molarMass(formula) == pytest.approx(total)


# =============================================================
# molarMassBreakdown — percentage mass contribution
# =============================================================

def test_breakdown_percentages_sum_to_100():
    formula = "Ca3(PO4)2"
    percentages = [percent for _, _, percent in
                   molarMassBreakdown(formula).values()]
    assert sum(percentages) == pytest.approx(100.0)


def test_breakdown_percentage_values():
    # Hand-computed: H2O total = 18.015 g/mol, so H = 2.016/18.015 x 100.
    breakdown = molarMassBreakdown("H2O")
    assert breakdown["H"][2] == pytest.approx(100 * 2.016 / 18.015)
    assert breakdown["O"][2] == pytest.approx(100 * 15.999 / 18.015)


def test_breakdown_percentage_single_element_is_100():
    breakdown = molarMassBreakdown("Fe")
    assert breakdown == {"Fe": (1, 55.845, 100.0)}


def test_breakdown_percentage_matches_contribution_over_total():
    # The percentage must be exactly the contribution divided by the
    # molar mass of the whole species, times 100.
    formula = "Fe2(SO4)3"
    breakdown = molarMassBreakdown(formula)
    total = sum(contribution for _, contribution, _ in breakdown.values())
    for _, contribution, percent in breakdown.values():
        assert percent == pytest.approx(100 * contribution / total)


def test_breakdown_percentage_with_atomic_masses_override():
    # Percentages must be based on the overridden masses, not the database.
    breakdown = molarMassBreakdown("D2O", atomicMasses={"D": 2.014})
    total = 2 * 2.014 + 15.999
    assert breakdown["D"] == (2, 2 * 2.014, pytest.approx(100 * 2 * 2.014 / total))
    assert breakdown["O"][2] == pytest.approx(100 * 15.999 / total)


# =============================================================
# atomicMasses override (isotopes / custom species)
# =============================================================

def test_atomic_masses_override():
    # Heavy water with deuterium supplied as a custom "element".
    assert molarMass("D2O", atomicMasses={"D": 2.014}) == pytest.approx(
        2 * 2.014 + 15.999
    )


def test_atomic_masses_override_existing_element():
    # Carbon-14 dating style override.
    assert molarMass("C", atomicMasses={"C": 14.003241}) == pytest.approx(
        14.003241
    )


def test_override_does_not_mutate_database():
    molarMass("D2O", atomicMasses={"D": 2.014})
    assert "D" not in ATOMIC_MASSES


# =============================================================
# Failure modes (fail hard with descriptive errors)
# =============================================================

def test_empty_formula():
    with pytest.raises(MolarMassError, match="empty"):
        molarMass("")


def test_non_string_input():
    with pytest.raises(MolarMassError, match="must be a string"):
        molarMass(42)  # type: ignore[arg-type]


def test_unknown_element():
    with pytest.raises(MolarMassError, match="Zz"):
        molarMass("ZzO2")


def test_unknown_element_mentions_database_and_override():
    with pytest.raises(MolarMassError, match="atomicMasses"):
        molarMass("XxH4")


def test_stray_hydrate_separator():
    with pytest.raises(MolarMassError, match="Empty formula part"):
        molarMass("H2O.")


def test_zero_hydrate_multiplier():
    with pytest.raises(MolarMassError, match="leading zero"):
        molarMass("CuSO4·05H2O")


def test_multiplier_without_elements():
    with pytest.raises(MolarMassError, match="not followed by"):
        molarMass("H2O·7")


def test_unbalanced_parentheses():
    with pytest.raises(FormulaParseError):
        molarMass("Pu(NO3")


def test_leading_zero_in_formula():
    with pytest.raises(FormulaParseError):
        molarMass("H02O")


def test_errors_are_value_errors():
    # MolarMassError should be catchable as ValueError by callers.
    assert issubclass(MolarMassError, ValueError)


# =============================================================
# particleCount: protons and electrons in a species
# =============================================================

def test_particle_count_neutral_molecule():
    result = particleCount("H2O")
    assert isinstance(result, ParticleCount)
    assert result.formula == "H2O"
    assert result.protons == 2 * 1 + 8
    assert result.charge == 0
    assert result.electrons == result.protons


def test_particle_count_caffeine():
    # C8H10N4O2: 8*6 + 10*1 + 4*7 + 2*8
    result = particleCount("C8H10N4O2")
    assert result.protons == 48 + 10 + 28 + 16
    assert result.electrons == result.protons


def test_particle_count_cation():
    result = particleCount("Fe^3+")
    assert result.protons == 26
    assert result.charge == 3
    assert result.electrons == 23


def test_particle_count_anion():
    result = particleCount("SO4^2-")
    assert result.protons == 16 + 4 * 8
    assert result.charge == -2
    assert result.electrons == result.protons + 2


def test_particle_count_bare_sign_notation():
    assert particleCount("OH-") == ParticleCount(
        formula="OH-", protons=9, electrons=10, charge=-1
    )


def test_particle_count_braced_charge_notation():
    braced = particleCount("Fe^{3+}")
    caret = particleCount("Fe^3+")
    assert (braced.protons, braced.electrons, braced.charge) == (
        caret.protons, caret.electrons, caret.charge
    )
    assert braced.formula == "Fe^{3+}"


def test_particle_count_free_electron():
    result = particleCount("e-")
    assert result.protons == 0
    assert result.charge == -1
    assert result.electrons == 1


def test_particle_count_hydrate():
    # CuSO4·5H2O: 29 + 16 + 4*8 + 10*1 + 5*8
    result = particleCount("CuSO4·5H2O")
    assert result.protons == 29 + 16 + 32 + 10 + 40
    assert result.charge == 0
    assert result.electrons == result.protons


def test_particle_count_ignores_charge_for_neutrals_consistency():
    # Same particle count whether written with an explicit neutral charge
    # or not is not possible (no neutral-charge notation), but a neutral
    # molecule and its ion must differ exactly by the charge.
    neutral = particleCount("Fe")
    cation = particleCount("Fe^2+")
    assert cation.protons == neutral.protons
    assert cation.electrons == neutral.electrons - 2


def test_particle_count_custom_isotope_atomic_number():
    # Deuterium: 1 proton per nucleus, like hydrogen.
    result = particleCount("D2O", atomicNumbers={"D": 1})
    assert result.protons == 10
    assert result.electrons == 10


def test_particle_count_unknown_element_fails_hard():
    with pytest.raises(MolarMassError, match="atomicNumbers"):
        particleCount("D2O")


@pytest.mark.parametrize("bad", [None, 42, True, ["H2O"]])
def test_particle_count_rejects_non_strings(bad):
    with pytest.raises(MolarMassError, match="must be a string"):
        particleCount(bad)


def test_particle_count_empty_formula():
    with pytest.raises(MolarMassError, match="empty"):
        particleCount("   ")


def test_particle_count_charge_above_protons_rejected():
    with pytest.raises(MolarMassError, match="negative|only has"):
        particleCount("H^2+")


def test_particle_count_ambiguous_bare_charge_rejected():
    with pytest.raises(FormulaParseError):
        particleCount("Fe3+")


def test_particle_count_multi_element_species_allowed():
    # Charged molecules (polyatomic ions) are the point of this function.
    result = particleCount("NH4^+")
    assert result.protons == 7 + 4
    assert result.electrons == 10
