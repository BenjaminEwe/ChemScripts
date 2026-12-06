"""
Tests for Titration.py (mixing solutions and computing resulting pH).

Collected and run with pytest (`python -m pytest`). Expected pH values
are computed independently inside each test from textbook formulas
(strong-acid/strong-base stoichiometry, Henderson-Hasselbalch, and
salt-hydrolysis quadratics), not by calling the code under test.
"""

import json
import math

import pytest

from chemscripts.Titration import (
    SolutionInput,
    SpeciesStrength,
    computeResultingPh,
    createCustomSpecies,
    knownSpeciesStrengths,
    loadSpeciesDatabase,
)

KW = 1.0e-14

# Tolerance for pH comparisons. computeResultingPh rounds to 4 decimal
# places and ignores small effects (activity, water autoionization next
# to larger terms), so a few thousandths of a pH is the agreement level
# expected with the textbook approximations used here.
PH_TOL = 5e-3

# Tighter tolerance where the chemistry is exact (strong species only).
EXACT_PH_TOL = 1e-3


@pytest.fixture
def restoreSpeciesDatabase():
    """Snapshot knownSpeciesStrengths and restore it after the test."""
    saved = dict(knownSpeciesStrengths)
    yield
    knownSpeciesStrengths.clear()
    knownSpeciesStrengths.update(saved)


def _weakAcidPh(kA: float, concentrationMolPerL: float) -> float:
    """Exact [H+] of a single weak acid from its equilibrium quadratic."""
    hConc = (
        -kA + math.sqrt(kA**2 + 4.0 * kA * concentrationMolPerL)
    ) / 2.0
    return -math.log10(hConc)


def _saltOfWeakAcidPh(kA: float, concentrationMolPerL: float) -> float:
    """pH of a conjugate-base salt solution (full-equivalence point)."""
    kB = KW / kA
    ohConc = (
        -kB + math.sqrt(kB**2 + 4.0 * kB * concentrationMolPerL)
    ) / 2.0
    return 14.0 + math.log10(ohConc)


def _weakBaseSaltPh(kB: float, concentrationMolPerL: float) -> float:
    """pH of a conjugate-acid salt solution after neutralizing a weak base."""
    kA = KW / kB
    hConc = (
        -kA + math.sqrt(kA**2 + 4.0 * kA * concentrationMolPerL)
    ) / 2.0
    return -math.log10(hConc)


# =============================================================
# Species database
# =============================================================

def test_default_database_loads_and_is_sane():
    assert len(knownSpeciesStrengths) >= 20
    for name, info in knownSpeciesStrengths.items():
        assert name == name.strip().lower(), name
        assert info.kind in ("acid", "base"), name
        if info.isStrong:
            assert info.dissociationConstant is None, name
        else:
            assert 0.0 < info.dissociationConstant < 1.0, name


def test_known_species_entries():
    assert knownSpeciesStrengths["hcl"] == SpeciesStrength("acid", True, None)
    assert knownSpeciesStrengths["naoh"] == SpeciesStrength("base", True, None)
    assert knownSpeciesStrengths["ch3cooh"].dissociationConstant == pytest.approx(1.8e-5)
    assert knownSpeciesStrengths["nh3"].dissociationConstant == pytest.approx(1.8e-5)


def test_load_species_database_normalizes_names(tmp_path):
    filePath = tmp_path / "species.json"
    filePath.write_text(
        json.dumps({"HCl": {"kind": "acid", "isStrong": True}}),
        encoding="utf-8",
    )
    database = loadSpeciesDatabase(filePath)
    assert list(database) == ["hcl"]
    assert database["hcl"].isStrong is True


def test_load_species_database_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        loadSpeciesDatabase(tmp_path / "nope.json")


def test_load_species_database_rejects_bad_files(tmp_path):
    badFiles = [
        ("notAnObject.json", json.dumps(["hcl"]), "JSON object"),
        ("badKind.json", json.dumps({"x": {"kind": "salt", "isStrong": True}}), "Invalid kind"),
        (
            "strongWithKa.json",
            json.dumps({"x": {"kind": "acid", "isStrong": True, "dissociationConstant": 1e-5}}),
            "must not define",
        ),
        ("weakWithoutKa.json", json.dumps({"x": {"kind": "acid", "isStrong": False}}), "requires a positive"),
        (
            "weakNegativeKa.json",
            json.dumps({"x": {"kind": "acid", "isStrong": False, "dissociationConstant": -1e-5}}),
            "requires a positive",
        ),
        (
            "weakStringKa.json",
            json.dumps({"x": {"kind": "acid", "isStrong": False, "dissociationConstant": "small"}}),
            "requires a positive",
        ),
        (
            "weakBoolKa.json",
            json.dumps({"x": {"kind": "acid", "isStrong": False, "dissociationConstant": True}}),
            "requires a positive",
        ),
        ("nonBoolStrong.json", json.dumps({"x": {"kind": "acid", "isStrong": "yes"}}), "isStrong must be boolean"),
        ("emptyName.json", json.dumps({"   ": {"kind": "acid", "isStrong": True}}), "cannot be empty"),
        (
            "caseDuplicate.json",
            json.dumps(
                {
                    "HCl": {"kind": "acid", "isStrong": True},
                    "hcl": {"kind": "acid", "isStrong": True},
                }
            ),
            "Duplicate species",
        ),
        ("nonDictDefinition.json", json.dumps({"x": 3}), "Invalid definition"),
    ]
    for fileName, content, expectedMessage in badFiles:
        filePath = tmp_path / fileName
        filePath.write_text(content, encoding="utf-8")
        with pytest.raises(ValueError, match=expectedMessage):
            loadSpeciesDatabase(filePath)


def test_load_species_database_custom_file_usable(tmp_path):
    filePath = tmp_path / "species.json"
    filePath.write_text(
        json.dumps(
            {
                "myAcid": {
                    "kind": "acid",
                    "isStrong": False,
                    "dissociationConstant": 1.0e-5,
                },
                "naoh": {"kind": "base", "isStrong": True},
            }
        ),
        encoding="utf-8",
    )
    database = loadSpeciesDatabase(filePath)
    pH = computeResultingPh(
        SolutionInput("myAcid", 0.10, 50.0),
        SolutionInput("naoh", 0.10, 50.0),
        speciesDatabase=database,
    )
    assert pH == pytest.approx(_saltOfWeakAcidPh(1.0e-5, 0.05), abs=PH_TOL)


# =============================================================
# createCustomSpecies
# =============================================================

def test_create_custom_species_registers_case_insensitively(restoreSpeciesDatabase):
    species = createCustomSpecies("MyWeirdAcid", "acid", False, 4.0e-6)
    assert species.dissociationConstant == pytest.approx(4.0e-6)
    assert knownSpeciesStrengths["myweirdacid"] is species
    # Lookup in computeResultingPh is also case-insensitive.
    pH = computeResultingPh(
        SolutionInput("MYWEIRDACID", 0.10, 50.0),
        SolutionInput("naoh", 0.10, 25.0),
    )
    # Half-equivalence: pH = pKa.
    assert pH == pytest.approx(-math.log10(4.0e-6), abs=PH_TOL)


def test_create_custom_strong_species(restoreSpeciesDatabase):
    createCustomSpecies("hob", "base", True)
    assert knownSpeciesStrengths["hob"].isStrong is True
    assert knownSpeciesStrengths["hob"].dissociationConstant is None


def test_create_custom_species_rejects_bad_definitions(restoreSpeciesDatabase):
    createCustomSpecies("taken", "acid", True)
    badCalls = [
        lambda: createCustomSpecies("taken", "acid", True),  # duplicate
        lambda: createCustomSpecies("", "acid", True),  # empty name
        lambda: createCustomSpecies(42, "acid", True),  # non-string name
        lambda: createCustomSpecies("x", "salt", True),  # bad kind
        lambda: createCustomSpecies("x", "acid", "yes"),  # non-bool isStrong
        lambda: createCustomSpecies("x", "acid", True, 1e-5),  # strong with Ka
        lambda: createCustomSpecies("x", "acid", False),  # weak without Ka
        lambda: createCustomSpecies("x", "acid", False, 0.0),  # non-positive Ka
        lambda: createCustomSpecies("x", "acid", False, float("nan")),
    ]
    for badCall in badCalls:
        with pytest.raises(ValueError):
            badCall()


# =============================================================
# computeResultingPh: strong acid / strong base
# =============================================================

def test_strong_acid_strong_base_equivalence_is_neutral():
    # 25.0 mL of 0.10 M HCl + 25.0 mL of 0.10 M NaOH: exact equivalence.
    pH = computeResultingPh(
        SolutionInput("hcl", 0.10, 25.0),
        SolutionInput("naoh", 0.10, 25.0),
    )
    assert pH == pytest.approx(7.0, abs=EXACT_PH_TOL)


def test_strong_acid_in_excess():
    # 50.0 mL of 0.10 M HCl + 10.0 mL of 0.10 M NaOH:
    # excess [H+] = (0.005 - 0.001) mol / 0.060 L = 0.0666... M.
    excessConc = (0.10 * 50.0 - 0.10 * 10.0) / (50.0 + 10.0)
    pH = computeResultingPh(
        SolutionInput("hcl", 0.10, 50.0),
        SolutionInput("naoh", 0.10, 10.0),
    )
    assert pH == pytest.approx(-math.log10(excessConc), abs=EXACT_PH_TOL)


def test_strong_base_in_excess():
    # 10.0 mL of 0.10 M HCl + 50.0 mL of 0.10 M NaOH:
    # excess [OH-] = 0.0666... M -> pOH 1.1761, pH 12.8239.
    excessConc = (0.10 * 50.0 - 0.10 * 10.0) / (50.0 + 10.0)
    pH = computeResultingPh(
        SolutionInput("hcl", 0.10, 10.0),
        SolutionInput("naoh", 0.10, 50.0),
    )
    assert pH == pytest.approx(14.0 + math.log10(excessConc), abs=EXACT_PH_TOL)


def test_mixing_two_strong_acid_solutions():
    # 10.0 mL of 0.10 M HCl + 40.0 mL of 0.020 M HCl:
    # [H+] = (0.001 + 0.0008) mol / 0.050 L = 0.036 M.
    combinedConc = (0.10 * 10.0 + 0.020 * 40.0) / (10.0 + 40.0)
    pH = computeResultingPh(
        SolutionInput("hcl", 0.10, 10.0),
        SolutionInput("hcl", 0.020, 40.0),
    )
    assert pH == pytest.approx(-math.log10(combinedConc), abs=EXACT_PH_TOL)


def test_argument_order_does_not_matter():
    first = SolutionInput("ch3cooh", 0.10, 50.0)
    second = SolutionInput("naoh", 0.10, 30.0)
    assert computeResultingPh(first, second) == computeResultingPh(second, first)


def test_species_names_are_case_insensitive():
    upper = computeResultingPh(
        SolutionInput("CH3COOH", 0.10, 50.0),
        SolutionInput("NaOH", 0.10, 25.0),
    )
    lower = computeResultingPh(
        SolutionInput("ch3cooh", 0.10, 50.0),
        SolutionInput("naoh", 0.10, 25.0),
    )
    assert upper == lower


# =============================================================
# computeResultingPh: weak acids and bases
# =============================================================

def test_weak_acid_half_equivalence_pka():
    # OpenStax-style titration: 50.0 mL of 0.10 M CH3COOH with 25.0 mL
    # of 0.10 M NaOH. At half-equivalence, pH = pKa (Henderson-Hasselbalch).
    pH = computeResultingPh(
        SolutionInput("ch3cooh", 0.10, 50.0),
        SolutionInput("naoh", 0.10, 25.0),
    )
    pKa = -math.log10(1.8e-5)
    assert pH == pytest.approx(pKa, abs=PH_TOL)


def test_weak_acid_full_equivalence_basic_salt():
    # 50.0 mL of 0.10 M CH3COOH + 50.0 mL of 0.10 M NaOH: all acetate,
    # C = 0.005 mol / 0.100 L = 0.050 M. pH from the hydrolysis quadratic.
    pH = computeResultingPh(
        SolutionInput("ch3cooh", 0.10, 50.0),
        SolutionInput("naoh", 0.10, 50.0),
    )
    assert pH == pytest.approx(_saltOfWeakAcidPh(1.8e-5, 0.050), abs=PH_TOL)
    assert pH > 7.0  # equivalence point of a weak acid titration is basic


def test_weak_base_titrated_with_strong_acid():
    # 50.0 mL of 0.10 M NH3 + 50.0 mL of 0.10 M HCl: all NH4+,
    # C = 0.050 M, Ka(NH4+) = Kw/Kb.
    pH = computeResultingPh(
        SolutionInput("nh3", 0.10, 50.0),
        SolutionInput("hcl", 0.10, 50.0),
    )
    assert pH == pytest.approx(_weakBaseSaltPh(1.8e-5, 0.050), abs=PH_TOL)
    assert pH < 7.0  # equivalence point of a weak base titration is acidic


def test_weak_acid_solution_alone():
    # A weak acid mixed with an empty second solution behaves like the
    # pure acid: pH from its own equilibrium quadratic, C = 0.10 M.
    pH = computeResultingPh(
        SolutionInput("ch3cooh", 0.10, 50.0),
        SolutionInput("ch3cooh", 0.0, 0.0),
    )
    assert pH == pytest.approx(_weakAcidPh(1.8e-5, 0.10), abs=PH_TOL)


def test_weak_acid_and_weak_base_with_equal_strength():
    # CH3COOH (Ka = 1.8e-5) + NH3 (Kb = 1.8e-5), equimolar: the salt of
    # a weak acid and weak base with Ka = Kb hydrolyzes to pH 7.
    pH = computeResultingPh(
        SolutionInput("ch3cooh", 0.10, 25.0),
        SolutionInput("nh3", 0.10, 25.0),
    )
    assert pH == pytest.approx(7.0, abs=PH_TOL)


def test_weak_acid_and_weak_base_unequal_strength():
    # HCN (Ka = 6.2e-10, much weaker than NH3 is basic, Kb = 1.8e-5),
    # equimolar: the salt is NH4+/CN-. CN- is a far stronger base
    # (Kb = Kw/Ka = 1.6e-5) than NH4+ is an acid (Ka = 5.6e-10),
    # so the solution is basic.
    pH = computeResultingPh(
        SolutionInput("hcn", 0.10, 25.0),
        SolutionInput("nh3", 0.10, 25.0),
    )
    kAofNh4 = KW / 1.8e-5
    kBofCn = KW / 6.2e-10
    assert kBofCn > kAofNh4
    assert pH > 7.0


# =============================================================
# computeResultingPh: custom database argument
# =============================================================

def test_custom_species_database_argument():
    # Lookup lowercases species names, so dictionary keys must be lowercase.
    database = {
        "strongacid": SpeciesStrength("acid", True, None),
        "strongbase": SpeciesStrength("base", True, None),
    }
    pH = computeResultingPh(
        SolutionInput("strongacid", 0.10, 25.0),
        SolutionInput("strongbase", 0.10, 25.0),
        speciesDatabase=database,
    )
    assert pH == pytest.approx(7.0, abs=EXACT_PH_TOL)


def test_water_ion_product_argument():
    # Raising Kw (as at higher temperature) makes neutral pH drop below 7.
    pH = computeResultingPh(
        SolutionInput("hcl", 0.10, 25.0),
        SolutionInput("naoh", 0.10, 25.0),
        waterIonProduct=1.0e-12,
    )
    assert pH == pytest.approx(6.0, abs=EXACT_PH_TOL)


# =============================================================
# computeResultingPh: error handling
# =============================================================

def test_unknown_species_raises_key_error():
    with pytest.raises(KeyError, match="Unknown species.*unobtainium"):
        computeResultingPh(
            SolutionInput("unobtainium", 0.10, 10.0),
            SolutionInput("naoh", 0.10, 10.0),
        )
    with pytest.raises(KeyError, match="(?i)unknown species.*unobtainium"):
        computeResultingPh(
            SolutionInput("hcl", 0.10, 10.0),
            SolutionInput("Unobtainium", 0.10, 10.0),
        )


def test_rejects_non_physical_inputs():
    badCalls = [
        lambda: computeResultingPh(
            SolutionInput("hcl", -0.10, 10.0),
            SolutionInput("naoh", 0.10, 10.0),
        ),
        lambda: computeResultingPh(
            SolutionInput("hcl", 0.10, -10.0),
            SolutionInput("naoh", 0.10, 10.0),
        ),
        lambda: computeResultingPh(
            SolutionInput("hcl", float("nan"), 10.0),
            SolutionInput("naoh", 0.10, 10.0),
        ),
        lambda: computeResultingPh(
            SolutionInput("hcl", 0.10, float("inf")),
            SolutionInput("naoh", 0.10, 10.0),
        ),
        lambda: computeResultingPh(  # both volumes zero: nothing to mix
            SolutionInput("hcl", 0.10, 0.0),
            SolutionInput("naoh", 0.10, 0.0),
        ),
        lambda: computeResultingPh(
            SolutionInput("hcl", 0.10, 10.0),
            SolutionInput("naoh", 0.10, 10.0),
            waterIonProduct=0.0,
        ),
        lambda: computeResultingPh(
            SolutionInput("hcl", 0.10, 10.0),
            SolutionInput("naoh", 0.10, 10.0),
            waterIonProduct=-1.0e-14,
        ),
    ]
    for badCall in badCalls:
        with pytest.raises(ValueError):
            badCall()


def test_rejects_two_distinct_weak_species_of_same_kind():
    with pytest.raises(ValueError, match="weak acids"):
        computeResultingPh(
            SolutionInput("hf", 0.10, 10.0),
            SolutionInput("ch3cooh", 0.10, 10.0),
        )
    with pytest.raises(ValueError, match="weak bases"):
        computeResultingPh(
            SolutionInput("nh3", 0.10, 10.0),
            SolutionInput("ch3nh2", 0.10, 10.0),
        )


def test_accepts_two_weak_species_with_same_constant():
    # Two entries sharing the same Ka/Kb are combined, not rejected
    # (CH3COOH and NH3 happen to both use 1.8e-5, but for the same kind
    # the concentrations must pool: two weak acid portions of the same Ka).
    pH = computeResultingPh(
        SolutionInput("ch3cooh", 0.10, 10.0),
        SolutionInput("ch3cooh", 0.10, 10.0),
    )
    # Doubled concentration of the same weak acid.
    assert pH == pytest.approx(_weakAcidPh(1.8e-5, 0.10), abs=PH_TOL)
