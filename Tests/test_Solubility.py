"""Tests for chemscripts.Solubility (OpenStax Table 4.1 solubility guidelines)."""

import pytest

from chemscripts import (
    SaltSolubility,
    SolubilityError,
    classifySalts,
    createCustomIon,
    insolubleSalts,
    loadIonDatabase,
    loadRuleDatabase,
    saltSolubility,
    solubleSalts,
    solubilityReport,
)


EIGHT_SALTS = [
    "AgNO3",
    "CaCO3",
    "PbCl2",
    "K2S",
    "BaSO4",
    "Mg(OH)2",
    "Na3PO4",
    "Fe(OH)3",
]


# =============================================================
# saltSolubility — soluble cases
# =============================================================

class TestSaltSolubilitySoluble:
    def test_always_soluble_cations(self):
        for formula in ["NaCl", "K2SO4", "Li2CO3", "RbI", "CsBr", "NH4NO3"]:
            result = saltSolubility(formula)
            assert result.solubility == "soluble"
            assert result.rule == "alkaliAmmonium"

    def test_simple_nitrate(self):
        result = saltSolubility("AgNO3")
        assert result.isSoluble is True
        assert result.rule == "nitrateAcetateChlorateBicarbonate"

    def test_soluble_halide(self):
        result = saltSolubility("FeCl3")
        assert result.isSoluble is True
        assert result.rule == "halides"

    def test_soluble_sulfate(self):
        result = saltSolubility("CuSO4")
        assert result.isSoluble is True
        assert result.rule == "sulfates"

    def test_soluble_hydroxide_exception_ba(self):
        result = saltSolubility("Ba(OH)2")
        assert result.isSoluble is True
        assert result.rule == "hydroxides"

    def test_soluble_sulfide_via_cation(self):
        result = saltSolubility("K2S")
        assert result.isSoluble is True
        assert (result.cation, result.anion, result.cationCount, result.anionCount) == (
            "K^+",
            "S^2-",
            2,
            1,
        )

    def test_acetate_and_chlorate(self):
        for formula in ["Pb(C2H3O2)2", "KClO3"]:
            assert saltSolubility(formula).isSoluble is True


# =============================================================
# saltSolubility — insoluble cases and exceptions
# =============================================================

class TestSaltSolubilityInsoluble:
    @pytest.mark.parametrize(
        "formula,rule",
        [
            ("AgCl", "halides"),
            ("PbI2", "halides"),
            ("Hg2Cl2", "halides"),
            ("CaF2", "fluorides"),
            ("FeF3", "fluorides"),
            ("BaSO4", "sulfates"),
            ("CaSO4", "sulfates"),
            ("PbSO4", "sulfates"),
            ("Ag2SO4", "sulfates"),
            ("CaCO3", "carbonateChromatePhosphateSulfide"),
            ("PbCrO4", "carbonateChromatePhosphateSulfide"),
            ("FePO4", "carbonateChromatePhosphateSulfide"),
            ("CuS", "carbonateChromatePhosphateSulfide"),
            ("Mg(OH)2", "hydroxides"),
            ("Fe(OH)3", "hydroxides"),
            ("Zn(OH)2", "hydroxides"),
        ],
    )
    def test_insoluble(self, formula, rule):
        result = saltSolubility(formula)
        assert result.isSoluble is False
        assert result.rule == rule

    def test_fluoride_group2_exception_covers_all_group2(self):
        for formula in ["MgF2", "CaF2", "SrF2", "BaF2", "BeF2"]:
            assert saltSolubility(formula).isSoluble is False

    def test_sulfate_group2_nonexception_cations_stay_soluble(self):
        for formula in ["MgSO4", "BeSO4"]:
            assert saltSolubility(formula).isSoluble is True


# =============================================================
# Salt splitting
# =============================================================

class TestSaltSplitting:
    def test_split_with_parenthesized_anion(self):
        result = saltSolubility("Fe2(SO4)3")
        assert (result.cation, result.anion) == ("Fe^3+", "SO4^2-")
        assert (result.cationCount, result.anionCount) == (2, 3)

    def test_split_ammonium_cation(self):
        result = saltSolubility("(NH4)3PO4")
        assert (result.cation, result.anion) == ("NH4^+", "PO4^3-")

    def test_mercury_i_cation(self):
        result = saltSolubility("Hg2(NO3)2")
        assert (result.cation, result.anion) == ("Hg2^2+", "NO3^-")

    def test_hydrate_is_stripped(self):
        result = saltSolubility("CuSO4·5H2O")
        assert result.formula == "CuSO4"
        assert result.isSoluble is True

    def test_hydrate_dot_ascii(self):
        assert saltSolubility("CuSO4.5H2O").formula == "CuSO4"
        assert saltSolubility("CuSO4*5H2O").formula == "CuSO4"

    def test_canonical_formula(self):
        assert saltSolubility(" PbCl2 ").formula == "PbCl2"


# =============================================================
# Failure modes (guideline 1: fail hard, descriptive)
# =============================================================

class TestFailures:
    def test_unknown_ion_raises(self):
        with pytest.raises(SolubilityError, match="NO2"):
            saltSolubility("KNO2")

    def test_unsplittable_formula_raises(self):
        with pytest.raises(SolubilityError, match="split"):
            saltSolubility("FeS2O3")

    def test_charged_input_rejected(self):
        with pytest.raises(SolubilityError, match="neutral"):
            saltSolubility("Ca^2+")

    def test_empty_formula_rejected(self):
        with pytest.raises(SolubilityError, match="empty"):
            saltSolubility("   ")

    def test_non_string_rejected(self):
        with pytest.raises(SolubilityError, match="must be a string"):
            saltSolubility(42)

    def test_malformed_formula_rejected(self):
        with pytest.raises(SolubilityError, match="invalid"):
            saltSolubility("Na(Cl")

    def test_classify_salts_requires_list(self):
        with pytest.raises(SolubilityError, match="list"):
            classifySalts("NaCl")


# =============================================================
# Batch helpers
# =============================================================

class TestBatchHelpers:
    def test_classify_salts_order_and_type(self):
        results = classifySalts(EIGHT_SALTS)
        assert all(isinstance(r, SaltSolubility) for r in results)
        assert [r.formula for r in results] == EIGHT_SALTS

    def test_eight_salt_question(self):
        assert solubleSalts(EIGHT_SALTS) == ["AgNO3", "K2S", "Na3PO4"]
        assert insolubleSalts(EIGHT_SALTS) == [
            "CaCO3",
            "PbCl2",
            "BaSO4",
            "Mg(OH)2",
            "Fe(OH)3",
        ]

    def test_soluble_and_insoluble_are_complementary(self):
        formulas = ["NaCl", "AgCl", "KNO3", "CaSO4"]
        assert sorted(solubleSalts(formulas) + insolubleSalts(formulas)) == sorted(
            ["NaCl", "AgCl", "KNO3", "CaSO4"]
        )

    def test_report_lines(self):
        report = solubilityReport(EIGHT_SALTS)
        lines = report.splitlines()
        assert len(lines) == 8
        assert "AgNO3" in lines[0]
        assert "SOLUBLE" in lines[0]
        assert "INSOLUBLE" in lines[1]

    def test_report_empty(self):
        assert solubilityReport([]) == ""


# =============================================================
# Custom ions (guideline 2)
# =============================================================

class TestCreateCustomIon:
    def test_custom_anion_enables_classification(self):
        ion = createCustomIon("NO2^-", "anion", name="nitrite ion")
        assert ion.formula == "NO2^-"

        result = saltSolubility("KNO2")
        assert result.isSoluble is True  # decided by the K+ cation rule
        assert result.anion == "NO2^-"

    def test_custom_anion_with_group(self):
        createCustomIon("CN^-", "anion", groups=["insolubleAnion"])
        result = saltSolubility("AgCN")
        assert result.isSoluble is False

    def test_custom_cation_always_soluble(self):
        createCustomIon("Tl^+", "cation", groups=["alwaysSoluble"])
        assert saltSolubility("TlCl").isSoluble is True

    def test_neutral_species_rejected(self):
        with pytest.raises(SolubilityError, match="charge"):
            createCustomIon("NO2", "anion")

    def test_kind_sign_mismatch_rejected(self):
        with pytest.raises(SolubilityError, match="negative charge"):
            createCustomIon("Na^+", "anion")
        with pytest.raises(SolubilityError, match="positive charge"):
            createCustomIon("Cl^-", "cation")

    def test_invalid_kind_rejected(self):
        with pytest.raises(SolubilityError, match="kind"):
            createCustomIon("NO2^-", "particle")

    def test_unknown_group_rejected(self):
        with pytest.raises(SolubilityError, match="unknown group"):
            createCustomIon("NO2^-", "anion", groups=["notAGroup"])

    def test_duplicate_rejected(self):
        with pytest.raises(SolubilityError, match="already exists"):
            createCustomIon("Ag^+", "cation")


# =============================================================
# Database loaders
# =============================================================

class TestDatabaseLoaders:
    def test_load_packaged_ions(self):
        ions = loadIonDatabase()
        assert ions["Na^+"].kind == "cation"
        assert "alwaysSoluble" in ions["Na^+"].groups
        assert ions["SO4^2-"].kind == "anion"

    def test_load_packaged_rules(self):
        rules = loadRuleDatabase()
        assert list(rules)[0] == "alkaliAmmonium"
        assert rules["halides"].exceptionCations == ("Ag^+", "Hg2^2+", "Pb^2+")

    def test_load_missing_file(self):
        with pytest.raises(FileNotFoundError):
            loadIonDatabase("does/not/exist.json")

    def test_load_invalid_ion(self, tmp_path):
        db = tmp_path / "ions.json"
        db.write_text(
            '{"Xyz^+": {"kind": "cation", "name": "x", "groups": "notalist"}}',
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="groups"):
            loadIonDatabase(db)

    def test_load_invalid_rule_references_unknown_cation(self, tmp_path):
        db = tmp_path / "rules.json"
        db.write_text(
            '{"x": {"kind": "anion", "groups": ["halide"], '
            '"solubility": "soluble", "exceptionCations": ["Zz^9+"], '
            '"description": "d"}}',
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="not in the ion database"):
            loadRuleDatabase(db)

    def test_load_invalid_rule_solubility(self, tmp_path):
        db = tmp_path / "rules.json"
        db.write_text(
            '{"x": {"kind": "anion", "groups": ["halide"], '
            '"solubility": "maybe", "description": "d"}}',
            encoding="utf-8",
        )
        with pytest.raises(ValueError, match="solubility"):
            loadRuleDatabase(db)


# =============================================================
# Package exports
# =============================================================

class TestPackageExports:
    def test_all_public_names_importable_from_package(self):
        import chemscripts

        for name in [
            "SaltSolubility",
            "SolubilityError",
            "SolubilityIon",
            "SolubilityRule",
            "classifySalts",
            "createCustomIon",
            "insolubleSalts",
            "loadIonDatabase",
            "loadRuleDatabase",
            "saltSolubility",
            "solubleSalts",
            "solubilityReport",
        ]:
            assert hasattr(chemscripts, name), name
            assert name in chemscripts.__all__, name
